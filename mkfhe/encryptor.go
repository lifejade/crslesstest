package mkfhe

// 원본 src/encryptor.jl 에 대응합니다.

import (
	"fmt"

	"github.com/tuneinsight/lattigo/v6/ring"
	"github.com/tuneinsight/lattigo/v6/utils/sampling"
)

type MKEncryptor struct {
	Key *CGSWKey
	Op  *MKOperator
	us  ring.Sampler
	gs  ring.Sampler
	buf ring.Poly
}

// NewMKEncryptor = MKEncryptor(key, σ, oper)
// 샘플러는 가장 큰 링 R_{QP_0P_1} 위에 만들고, 암호문 수준에 맞춰 AtLevel 로 씁니다.
// key 는 그 링의 소수를 모두 가져야 합니다 (TernaryCGSWKey(op.RFull, …)).
func NewMKEncryptor(key *CGSWKey, sigma float64, op *MKOperator) (*MKEncryptor, error) {
	if key.Val[0].Level() < op.RFull.Level() {
		return nil, fmt.Errorf("NewMKEncryptor: 비밀키가 QP 의 모든 소수를 갖지 않습니다 (TernaryCGSWKey(op.RFull, …) 로 생성)")
	}
	prng, err := sampling.NewPRNG()
	if err != nil {
		return nil, err
	}
	us, err := ring.NewSampler(prng, op.RFull, ring.Uniform{}, false)
	if err != nil {
		return nil, err
	}
	gs, err := ring.NewSampler(prng, op.RFull, ring.DiscreteGaussian{Sigma: sigma, Bound: 6 * sigma}, false)
	if err != nil {
		return nil, err
	}
	return &MKEncryptor{Key: key, Op: op, us: us, gs: gs, buf: op.RFull.NewPoly()}, nil
}

// SalweSampleTo = salwe_sample_to!: res = (e_1 - a·s_1, ..., e_K - a·s_K, a)
// res 의 수준 (Q, QP_0, QP_0P_1) 에 맞는 링에서 샘플합니다.
func (e *MKEncryptor) SalweSampleTo(res Tensor) {
	level := res[0].Level()
	r := e.Op.ringAt(level)
	us, gs := e.us, e.gs
	if level != e.Op.RFull.Level() {
		us, gs = us.AtLevel(level), gs.AtLevel(level)
	}
	K := len(res) - 1
	us.Read(res[K]) // a: NTT 영역에서 바로 균등 샘플
	for i := 0; i < K; i++ {
		gs.Read(res[i])
		r.NTT(res[i], res[i])
		r.MulCoeffsBarrett(res[K], e.Key.Val[i], e.buf)
		r.Sub(res[i], e.buf, res[i])
	}
}

func (e *MKEncryptor) SalweSample(K int) Tensor {
	res := NewTensor(e.Op.R, K+1)
	e.SalweSampleTo(res)
	return res
}

// Phase = phase(ct, entor): res_i = ct_i + ct_{K+1}·s_i (계수 형식으로 반환)
func (e *MKEncryptor) Phase(ct Tensor) Tensor {
	r := e.Op.R
	K := len(ct) - 1
	res := NewTensor(r, K)
	for i := 0; i < K; i++ {
		res[i].Copy(ct[i])
		r.MulCoeffsBarrettThenAdd(ct[K], e.Key.Val[i], res[i])
		r.INTT(res[i], res[i])
	}
	return res
}

// CGSWEncryptConst = cgsw_encrypt(PlainConst(m), k, entor)
func (e *MKEncryptor) CGSWEncryptConst(m uint64, k int) *CGSW {
	res := NewCGSW(e.Op.R, k, e.Op.Glen)
	e.CGSWEncryptConstTo(res, m)
	return res
}

func (e *MKEncryptor) CGSWEncryptConstTo(res *CGSW, m uint64) {
	op := e.Op
	glen := op.Glen
	K := len(res.Stack)/glen - 1
	c := make([]uint64, len(op.R.SubRings))
	for i := 1; i <= K+1; i++ {
		for j := 1; j <= glen; j++ {
			row := res.Stack[(i-1)*glen+j-1]
			e.SalweSampleTo(row)
			for l, s := range op.R.SubRings {
				c[l] = ring.BRed(op.Gvec[j-1][l], m%s.Modulus, s.Modulus, s.BRedConstant)
			}
			op.addRNSScalar(row[i-1], c)
		}
	}
}

// CGSWEncryptPolyTo = cgsw_encrypt_to!(res, PlainPoly(m), entor). m 은 NTT 형식.
// res 가 QP_0 수준 (평가키) 이면 가젯 P_0·g 로 암호화합니다 (신규). m 은 res 이상의 수준이어야 합니다.
func (e *MKEncryptor) CGSWEncryptPolyTo(res *CGSW, m ring.Poly) {
	op := e.Op
	glen := op.Glen
	K := len(res.Stack)/glen - 1
	r, gvec := op.R, op.Gvec
	if op.isKS(res) {
		r, gvec = op.RQP0, op.GvecKS
	}
	for i := 1; i <= K+1; i++ {
		for j := 1; j <= glen; j++ {
			row := res.Stack[(i-1)*glen+j-1]
			e.SalweSampleTo(row)
			mulRNSScalarThenAddR(r, m, gvec[j-1], row[i-1])
		}
	}
}

// EvkEncrypt = evk_encrypt(K, entor): 자기 비밀키 각 성분 s_i 의 cGSW 암호문.
// 키스위칭키이므로 R_{QP_0} 에서 가젯 P_0·g 로 만듭니다 (P_0 가 없으면 원본과 같이 R_Q, 가젯 g).
func (e *MKEncryptor) EvkEncrypt(K int) *EvalKey {
	res := NewEvalKey(e.Op.RQP0, K, e.Op.Glen)
	for i := 0; i < K; i++ {
		e.CGSWEncryptPolyTo(res.Vals[i], e.Key.Val[i])
	}
	return res
}

// encryptGadgetBlock 은 링 r 에서 가젯 gvec 의 K차원 블록 (K+1 행 × len(gvec) 열) 을 새로 암호화합니다 (신규).
// 열 j 의 위상: S·X[j] = gvec_j·(msgs[0], …, msgs[K−1]). msgs[row] 가 영값 ring.Poly{} 이면 그 행의 메시지는 0.
func (e *MKEncryptor) encryptGadgetBlock(r *ring.Ring, gvec [][]uint64, K int, msgs []ring.Poly) GadgetBlock {
	h := NewGadgetBlock(r, K+1, len(gvec))
	for j := range h {
		e.SalweSampleTo(h[j])
		for row, m := range msgs {
			if m.Coeffs != nil {
				mulRNSScalarThenAddR(r, m, gvec[j], h[j][row])
			}
		}
	}
	return h
}

// tMinusShift 는 (t − Πt)_r = t_r − t_{(r−1) mod K} 를 링 r 에서 계산합니다.
func (e *MKEncryptor) tMinusShift(r *ring.Ring, K int) []ring.Poly {
	t := e.Key.Val
	md := NewTensor(r, K)
	for row := 0; row < K; row++ {
		r.Sub(t[row], t[(row-1+K)%K], md[row])
	}
	return md
}

// HDeltaBEncrypt 는 Method B 의 H_Δ^B 를 R_{QP_0} 에서 새로 암호화합니다 (신규, P_0 필요).
// 열 j (j < Glen, Q 의 숫자) 의 위상: S·H_Δ^B[j] = P_0·g_j·(t − Πt),  (Πt)_r = t_{(r−1) mod K}.
func (e *MKEncryptor) HDeltaBEncrypt(K int) GadgetBlock {
	op := e.Op
	return e.encryptGadgetBlock(op.RQP0, op.GvecKS, K, e.tMinusShift(op.RQP0, K))
}

// HDeltaEncrypt 는 H_Δ 를 R_{QP_0P_1} 에서 새로 암호화합니다 (신규).
// 열 j (j < GlenH, QP_0 의 숫자) 의 위상: S·H_Δ[j] = P_1·g'_j·(t − Πt),  (Πt)_r = t_{(r−1) mod K}.
func (e *MKEncryptor) HDeltaEncrypt(K int) GadgetBlock {
	op := e.Op
	return e.encryptGadgetBlock(op.RFull, op.GvecH, K, e.tMinusShift(op.RFull, K))
}

// U0HEncrypt 는 방법1+2 의 U_0^H 를 R_{QP_0P_1} 에서 새로 암호화합니다 (신규).
// cGSW_t(t_0) 의 블록 0 을 H_Δ 와 같은 수준·가젯으로 만든 것입니다.
// 열 j (j < GlenH, QP_0 의 숫자) 의 위상: S·U_0^H[j] = P_1·g'_j·t_0 e_0.
func (e *MKEncryptor) U0HEncrypt(K int) GadgetBlock {
	op := e.Op
	msgs := make([]ring.Poly, K)
	msgs[0] = e.Key.Val[0]
	return e.encryptGadgetBlock(op.RFull, op.GvecH, K, msgs)
}

// JointDecryptor = JointDecryptor(keys, oper)
type JointDecryptor struct {
	Keys     []*CGSWKey
	JointKey []ring.Poly // NTT 형식
	Op       *MKOperator
}

func NewJointDecryptor(keys []*CGSWKey, op *MKOperator) *JointDecryptor {
	r := op.R
	n := len(keys)
	jk := make([]ring.Poly, n)
	for i := 1; i <= n; i++ {
		// jointkey[i] = s_{i,1} + Σ_{j=2}^{i} jointkey[j-1] · s_{i,j}
		jk[i-1] = *keys[i-1].Val[0].CopyNew()
		for j := 2; j <= i; j++ {
			r.MulCoeffsBarrettThenAdd(jk[j-2], keys[i-1].Val[j-1], jk[i-1])
		}
	}
	return &JointDecryptor{Keys: keys, JointKey: jk, Op: op}
}

// JointDecrypt = joint_decrypt(ct, jd): ct_1 + Σ_i ct_{i+1}·jointkey_i  (NTT 형식으로 반환)
func (jd *JointDecryptor) JointDecrypt(ct Tensor) ring.Poly {
	r := jd.Op.R
	res := *ct[0].CopyNew()
	for i := 1; i <= len(jd.Keys); i++ {
		r.MulCoeffsBarrettThenAdd(ct[i], jd.JointKey[i-1], res)
	}
	return res
}
