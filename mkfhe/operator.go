package mkfhe

// 원본 src/operator.jl 에 대응합니다.

import (
	"fmt"
	"math"
	"math/big"

	"github.com/tuneinsight/lattigo/v6/ring"
)

// MKOperator 는 링, 가젯 벡터, 작업 버퍼를 묶은 것입니다.
//
// Special modulus (신규, CKKS 의 hybrid 키스위칭과 같은 방식). 소수 순서는 Q, P_0, P_1 입니다.
//   - 일반 암호문 (사용자 cGSW, MGSW) 은 R = R_Q 에 있습니다.
//   - 평가키 G_h 와 압축키 U_i, V_h 는 RQP0 = R_{QP_0} 에서 가젯 P_0·g (g 는 Q 의 RNS 가젯) 로 만듭니다.
//     키스위칭 (평가키와의 외부곱) 은 Q 숫자들을 QP_0 로 ModUp → QP_0 에서 곱 → P_0 로 ModDown 합니다.
//   - H_Δ 는 RFull = R_{QP_0P_1} 에서 가젯 P_1·g' (g' 는 QP_0 의 RNS 가젯) 로 만들고,
//     Up key 재귀 (UpKeyStep) 에서 QP_0 숫자로 분해 → QP_0P_1 에서 곱 → P_1 로 ModDown 합니다.
//
// P_l 이 없으면 (Params.P 가 짧으면) 해당 링은 아래 링과 같고 ModDown 은 생략되어, 기존 동작과 같습니다.
type MKOperator struct {
	Params MKParameters
	R      *ring.Ring
	Glen   int
	Gvec   [][]uint64 // Gvec[i][l] = g_i mod q_l,  g_i = (Q/q_i)·[(Q/q_i)^{-1}]_{q_i}

	RQP0, RFull  *ring.Ring // R_{QP_0}, R_{QP_0P_1} (P 가 없으면 R / RQP0 와 같은 포인터)
	P0Len, P1Len int        // P_0, P_1 소수 개수 (0 가능)
	GvecKS       [][]uint64 // 평가키 가젯 (신규): GvecKS[j][l] = P_0·g_j mod (QP_0 의 l 번째 소수), j < Glen
	GlenH        int        // H_Δ 가젯 길이 = len(Q) + len(P_0)
	GvecH        [][]uint64 // H_Δ 가젯 (신규): GvecH[j][l] = P_1·g'_j mod (QP_0P_1 의 l 번째 소수), j < GlenH
	P0ModQ       []uint64   // P_0 mod q_l (신규, P_0 없으면 1)

	Count OpCount // 압축/복원 연산 횟수 (신규, 측정용)

	beP0 *ring.BasisExtender // QP_0 → Q ModDown (P_0 없으면 nil)
	beP1 *ring.BasisExtender // QP_0P_1 → QP_0 ModDown (P_1 없으면 nil)

	ctBuff    []Tensor      // 원본 ct_buff
	decBuff   [][]ring.Poly // 원본 tensor_buff (분해 결과)
	ctBuffKS  []Tensor      // QP_0 수준 누산 버퍼 (신규)
	decBuffKS [][]ring.Poly // QP_0 로 ModUp 된 분해 결과 (신규)
	inttBuf   ring.Poly     // RFull 수준
}

// rnsGadget 은 digits 의 RNS 가젯 g_i = (D/d_i)·[(D/d_i)^{-1}]_{d_i} (D = Π digits) 에 scale 을 곱해
// moduli 각각으로 줄인 표를 돌려줍니다: out[i][l] = scale·g_i mod moduli[l].
func rnsGadget(digits, moduli []uint64, scale *big.Int) [][]uint64 {
	D := big.NewInt(1)
	for _, d := range digits {
		D.Mul(D, new(big.Int).SetUint64(d))
	}
	out := make([][]uint64, len(digits))
	for i, d := range digits {
		di := new(big.Int).SetUint64(d)
		tilde := new(big.Int).Quo(D, di)
		inv := new(big.Int).ModInverse(new(big.Int).Mod(tilde, di), di)
		g := new(big.Int).Mul(tilde, inv)
		g.Mul(g, scale)
		out[i] = make([]uint64, len(moduli))
		for l, m := range moduli {
			out[i][l] = new(big.Int).Mod(g, new(big.Int).SetUint64(m)).Uint64()
		}
	}
	return out
}

// OpCount 는 복원 과정의 연산 횟수입니다 (신규). Decomp = 다항식 하나의 gadget 분해,
// GadgetMul = (행×d) 가젯 블록과 분해 벡터 하나의 곱, RStep = 𝓡 (UpKeyStep) 적용 횟수 (블록 단위).
type OpCount struct{ Decomp, GadgetMul, RStep int }

func prodBig(xs []uint64) *big.Int {
	p := big.NewInt(1)
	for _, x := range xs {
		p.Mul(p, new(big.Int).SetUint64(x))
	}
	return p
}

func NewMKOperator(p MKParameters) (*MKOperator, error) {
	r, err := ring.NewRing(p.N, p.Q)
	if err != nil {
		return nil, err
	}
	K, qlen := p.MaxParties, len(p.Q)
	glen := int(math.Ceil(float64(qlen) / float64(p.Dlen)))
	if p.Dlen != 1 && len(p.P) > 0 {
		return nil, fmt.Errorf("special modulus 는 Dlen = 1 에서만 지원합니다")
	}
	if len(p.P) > 2 {
		return nil, fmt.Errorf("special modulus 는 최대 2 개 (P_0, P_1) 입니다: %d 개", len(p.P))
	}

	// 가젯 벡터 (Decomposer(Q, dlen=1))
	gvec := rnsGadget(p.Q[:glen], p.Q, big.NewInt(1))

	op := &MKOperator{Params: p, R: r, Glen: glen, Gvec: gvec}

	// Special modulus 링과 ModDown 기저 확장기
	var P0, P1 []uint64
	if len(p.P) > 0 {
		P0 = p.P[0]
	}
	if len(p.P) > 1 {
		P1 = p.P[1]
	}
	op.P0Len, op.P1Len = len(P0), len(P1)
	qp0 := append(append([]uint64{}, p.Q...), P0...)
	full := append(append([]uint64{}, qp0...), P1...)
	op.RQP0, op.RFull = r, r
	if len(P0) > 0 {
		if op.RQP0, err = ring.NewRing(p.N, qp0); err != nil {
			return nil, err
		}
		rP0, err := ring.NewRing(p.N, P0)
		if err != nil {
			return nil, err
		}
		op.beP0 = ring.NewBasisExtender(r, rP0)
	}
	op.RFull = op.RQP0
	if len(P1) > 0 {
		if op.RFull, err = ring.NewRing(p.N, full); err != nil {
			return nil, err
		}
		rP1, err := ring.NewRing(p.N, P1)
		if err != nil {
			return nil, err
		}
		op.beP1 = ring.NewBasisExtender(op.RQP0, rP1)
	}
	op.GvecKS = rnsGadget(p.Q[:glen], qp0, prodBig(P0))
	op.P0ModQ = make([]uint64, len(p.Q))
	P0big := prodBig(P0)
	for l, q := range p.Q {
		op.P0ModQ[l] = new(big.Int).Mod(P0big, new(big.Int).SetUint64(q)).Uint64()
	}
	op.GlenH = len(qp0)
	op.GvecH = rnsGadget(qp0, full, prodBig(P1))
	op.inttBuf = op.RFull.NewPoly()

	op.ctBuff = make([]Tensor, 4)
	op.ctBuffKS = make([]Tensor, 2)
	for i := range op.ctBuff {
		op.ctBuff[i] = NewTensor(r, K+1)
	}
	for i := range op.ctBuffKS {
		op.ctBuffKS[i] = NewTensor(op.RQP0, K+1)
	}
	op.decBuff = make([][]ring.Poly, K+2)
	op.decBuffKS = make([][]ring.Poly, K+2)
	for i := range op.decBuff {
		op.decBuff[i] = NewTensor(r, glen)
		op.decBuffKS[i] = NewTensor(op.RQP0, glen)
	}
	return op, nil
}

// LevelQ, LevelQP0, LevelFull 은 각 링의 수준 (소수 개수 − 1) 입니다.
func (op *MKOperator) LevelQ() int    { return op.R.Level() }
func (op *MKOperator) LevelQP0() int  { return op.RQP0.Level() }
func (op *MKOperator) LevelFull() int { return op.RFull.Level() }

// ringAt 은 수준 level (= 다항식의 소수 개수 − 1) 에 맞는 링을 돌려줍니다.
func (op *MKOperator) ringAt(level int) *ring.Ring {
	switch level {
	case op.R.Level():
		return op.R
	case op.RQP0.Level():
		return op.RQP0
	case op.RFull.Level():
		return op.RFull
	}
	return op.RFull.AtLevel(level)
}

// isKS 는 ct 가 키스위칭용 (QP_0 수준) 암호문인지 알려줍니다. P_0 가 없으면 항상 false.
func (op *MKOperator) isKS(ct *CGSW) bool {
	return op.P0Len > 0 && ct.Stack[0][0].Level() == op.RQP0.Level()
}

// modDownP0 은 QP_0 수준 텐서 src 를 P_0 로 나눠 반올림한 Q 수준 결과를 dst 에 씁니다 (NTT 입출력).
func (op *MKOperator) modDownP0(dst, src Tensor) {
	lq := op.R.Level()
	for i := range dst {
		pQ := ring.Poly{Coeffs: src[i].Coeffs[:lq+1]}
		pP := ring.Poly{Coeffs: src[i].Coeffs[lq+1 : lq+1+op.P0Len]}
		op.beP0.ModDownQPtoQNTT(lq, op.P0Len-1, pQ, pP, dst[i])
	}
}

// modDownP1 은 QP_0P_1 수준 텐서 src 를 P_1 로 나눠 반올림한 QP_0 수준 결과를 dst 에 씁니다 (NTT 입출력).
func (op *MKOperator) modDownP1(dst, src Tensor) {
	lq := op.RQP0.Level()
	for i := range dst {
		pQ := ring.Poly{Coeffs: src[i].Coeffs[:lq+1]}
		pP := ring.Poly{Coeffs: src[i].Coeffs[lq+1 : lq+1+op.P1Len]}
		op.beP1.ModDownQPtoQNTT(lq, op.P1Len-1, pQ, pP, dst[i])
	}
}

// ---------------- 다항식 보조 연산 ----------------

func (op *MKOperator) addTensor(res, a, b Tensor) {
	for i := range res {
		op.R.Add(a[i], b[i], res[i])
	}
}

// addRNSScalar: p += c (상수 다항식, NTT 형식이므로 모든 슬롯에 더함)
func (op *MKOperator) addRNSScalar(p ring.Poly, c []uint64) {
	for l, s := range op.R.SubRings {
		s.AddScalar(p.Coeffs[l], c[l], p.Coeffs[l])
	}
}

// mulRNSScalarThenAdd: out += p ⊙ c  (Q 의 소수들에서)
func (op *MKOperator) mulRNSScalarThenAdd(p ring.Poly, c []uint64, out ring.Poly) {
	mulRNSScalarThenAddR(op.R, p, c, out)
}

// mulRNSScalarThenAddR: out += p ⊙ c  (링 r 의 수준까지의 소수들에서)
func mulRNSScalarThenAddR(r *ring.Ring, p ring.Poly, c []uint64, out ring.Poly) {
	for l, s := range r.SubRings[:r.Level()+1] {
		s.MulScalarMontgomeryThenAdd(p.Coeffs[l], ring.MForm(c[l], s.Modulus, s.BRedConstant), out.Coeffs[l])
	}
}

// DecomposeTo 는 decompose_to! (dlen=1): x(NTT) 의 각 Q 의 RNS 성분을 중심 표현으로 dst 의 모든 소수에 확장한 뒤 NTT 합니다.
// dst 가 QP_0 수준이면 이것이 키스위칭의 ModUp 입니다 (신규). Q 수준이면 원본과 같습니다.
func (op *MKOperator) DecomposeTo(dst []ring.Poly, x ring.Poly) {
	op.decomposeTo(dst, x, op.Glen)
}

// decomposeTo 는 x 의 처음 ndig 개 소수를 숫자로 삼아 분해합니다 (x 는 ndig 개 이상의 소수를 가져야 함).
// dst[i] 는 i 번째 숫자를 dst[i] 의 수준까지 중심 표현으로 확장한 것 (NTT).
func (op *MKOperator) decomposeTo(dst []ring.Poly, x ring.Poly, ndig int) {
	full := op.RFull
	op.ringAt(ndig-1).INTT(x, op.inttBuf)
	N := full.N()
	for i := 0; i < ndig; i++ {
		qi := full.SubRings[i].Modulus
		half := qi >> 1
		src := op.inttBuf.Coeffs[i]
		d := dst[i]
		rd := op.ringAt(d.Level())
		for l, s := range rd.SubRings[:rd.Level()+1] {
			ql := s.Modulus
			out := d.Coeffs[l]
			if l == i {
				copy(out, src)
				continue
			}
			for n := 0; n < N; n++ {
				v := src[n]
				if v <= half {
					out[n] = v % ql
				} else {
					neg := (qi - v) % ql
					if neg == 0 {
						out[n] = 0
					} else {
						out[n] = ql - neg
					}
				}
			}
		}
		rd.NTT(d, d)
	}
}

// ---------------- 원본 operator.jl 의 함수들 ----------------

// HoistedVectorExtProd = hoisted_vector_extprod_to!(res, decv, ct; zeroidx)
//
// ct 가 QP_0 수준 (평가키) 이면 키스위칭입니다 (신규): decv 는 QP_0 로 ModUp 된 숫자여야 하고,
// QP_0 에서 곱한 뒤 P_0 로 ModDown 하여 Q 수준 res 에 씁니다. ct 가 Q 수준이면 원본과 같습니다
// (decv 가 QP_0 수준이어도 Q 의 소수만 씁니다).
func (op *MKOperator) HoistedVectorExtProd(res Tensor, decv [][]ring.Poly, ct *CGSW, zeroidx int) {
	k := ct.Parties()
	if len(res) != k+1 || (len(decv) != k && len(decv) != k+1) || len(ct.Stack) != (k+1)*ct.Glen {
		panic("HoistedVectorExtProd: 차원이 맞지 않습니다")
	}
	ks := op.isKS(ct)
	r, acc := op.R, op.ctBuff[0][:k+1]
	if ks {
		if decv[0][0].Level() < op.RQP0.Level() {
			panic("HoistedVectorExtProd: 평가키와 곱하려면 QP_0 로 ModUp 된 분해가 필요합니다")
		}
		r, acc = op.RQP0, op.ctBuffKS[0][:k+1]
	}
	acc.Zero()
	for i := 0; i < min(len(decv), zeroidx); i++ {
		for j := 0; j < op.Glen; j++ {
			row := ct.Stack[i*op.Glen+j]
			for idx := 0; idx <= k; idx++ {
				r.MulCoeffsBarrettThenAdd(decv[i][j], row[idx], acc[idx])
			}
		}
	}
	if ks {
		op.modDownP0(res, acc)
		return
	}
	res.CopyFrom(acc)
}

// decBufFor 는 ct 와 곱할 분해 결과 버퍼를 고릅니다 (평가키면 QP_0 수준).
func (op *MKOperator) decBufFor(ct *CGSW) [][]ring.Poly {
	if op.isKS(ct) {
		return op.decBuffKS
	}
	return op.decBuff
}

// VectorExtProd = vector_extprod_to!(res, v, ct; zeroidx).  zeroidx 를 쓰지 않으려면 math.MaxInt.
// ct 가 평가키 (QP_0) 이면 ModUp → 곱 → ModDown 키스위칭입니다.
func (op *MKOperator) VectorExtProd(res, v Tensor, ct *CGSW, zeroidx int) {
	vlen := len(v)
	dec := op.decBufFor(ct)
	for i := 0; i < min(vlen, zeroidx); i++ {
		op.DecomposeTo(dec[i], v[i])
	}
	op.HoistedVectorExtProd(res, dec[:vlen], ct, zeroidx)
}

// MGSWExtend = mgsw_extend!(res, ct, idx, evk). idx 는 원본과 같이 1부터 시작하는 당사자 번호입니다.
// ct 는 idx 로, evk[i] 는 i+1 로 Shrink 되어 있어야 합니다.
func (op *MKOperator) MGSWExtend(res *MGSW, ct *CGSW, idx int, evk []*EvalKey) {
	n, glen := len(evk), op.Glen

	for i := 1; i <= glen; i++ {
		res.Basket[0].Stack[i-1].Zero()
		op.addRNSScalar(res.Basket[0].Stack[i-1][0], op.Gvec[i-1])
	}

	for i := 1; i <= n; i++ {
		for j := 1; j <= glen; j++ {
			target := res.Basket[i].Stack[j-1]
			target.Zero()
			acci := target[:i+1]
			tmp := op.ctBuff[1][:i+1]

			if i != idx {
				for k := 1; k <= i; k++ {
					acctmp := res.Basket[k-1].Stack[j-1][:i]
					z := k
					if i > idx {
						z = max(k, idx+1)
					}
					op.VectorExtProd(tmp, acctmp, evk[i-1].Vals[k-1], z)
					op.addTensor(acci, acci, tmp)
				}
			} else {
				decbuff := op.decBufFor(evk[i-1].Vals[0])[:i] // 평가키와도 곱하므로 QP_0 로 ModUp
				for k := 1; k <= i; k++ {
					acckprev := res.Basket[k-1].Stack[j-1][:i]
					accknext := res.Basket[k-1].Stack[j-1][:i+1]
					for l := 1; l <= k; l++ {
						op.DecomposeTo(decbuff[l-1], acckprev[l-1])
					}
					op.HoistedVectorExtProd(accknext, decbuff, ct, k)
					op.HoistedVectorExtProd(tmp, decbuff, evk[i-1].Vals[k-1], k)
					op.addTensor(acci, acci, tmp)
				}
				op.VectorExtProd(acci, acci, ct, math.MaxInt)
			}
		}
	}
}

// HoistedExternalProduct = hoisted_external_product_to!(res, decxi, y)
func (op *MKOperator) HoistedExternalProduct(res Tensor, decxi [][]ring.Poly, y *MGSW) {
	k := len(y.Basket[0].Stack[0]) - 1
	if len(res) != k+1 || len(decxi) != k+1 {
		panic("HoistedExternalProduct: 차원이 맞지 않습니다")
	}
	acc := op.ctBuff[0][:k+1]
	acc.Zero()
	for i := 0; i <= k; i++ {
		for j := 0; j < op.Glen; j++ {
			row := y.Basket[i].Stack[j]
			for idx := 0; idx <= k; idx++ {
				op.R.MulCoeffsBarrettThenAdd(decxi[i][j], row[idx], acc[idx])
			}
		}
	}
	res.CopyFrom(acc)
}

// InternalProduct = internal_product_to!(res, x, y): h(x)^T · y
func (op *MKOperator) InternalProduct(res, x, y *MGSW) {
	k := len(x.Basket[0].Stack[0]) - 1
	if len(res.Basket) != k+1 || len(x.Basket) != k+1 || len(y.Basket) != k+1 {
		panic("InternalProduct: 차원이 맞지 않습니다")
	}
	dec := op.decBuff[:k+1]
	for i := 0; i <= k; i++ {
		for j := 0; j < op.Glen; j++ {
			for idx := 0; idx <= k; idx++ {
				op.DecomposeTo(dec[idx], x.Basket[i].Stack[j][idx])
			}
			op.HoistedExternalProduct(res.Basket[i].Stack[j], dec, y)
		}
	}
}
