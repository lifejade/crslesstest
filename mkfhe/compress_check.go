package mkfhe

// 평가키 압축 실험 (신규). go test 와 cmd/evkcompress 에서 함께 씁니다.
//
//	테스트 1 (ExtensionNoiseTest): 입력 cLEV_{t_0}(μ), cGSW_{t_0}(μ) 를 방법1 (Method A), 방법2 (Method B) 키로
//	K차원으로 확장했을 때의 잔차를, 같은 메시지를 직접 암호화한 기존 cLEV_t(μ), cGSW_t(μ) 의 잔차와 비교합니다.
//	cGSW 확장의 블록 0..K−1 은 입력 블록 0 (= cLEV_{t_0}(μ)) 의 cLEV 확장 그 자체이므로 (ExtendCLEVA/B),
//	cLEV 결과는 따로 만들지 않고 그 블록들로 봅니다. 블록 K (마지막) 만 cGSW 전용입니다.
//
//	테스트 2 (MGSWExtensionTest): 기존 crsless 의 MGSW 확장 (MGSWExtend) 을 원본 평가키로 한 것과,
//	평가키 곱을 방법2 키로 대신한 것 (MGSWExtendB), 방법1+2 로 QP_0 에서 복원한 cLEV_t(t_h) 로 한 것
//	(DecompressCLEVAB → MGSWExtend) 의 MGSW 잔차를 비교합니다.
//
// 잔차 = max_{열 j, 행 r} ‖ (X[j][r] + X[j][마스크]·t_r) − g_j·msg_r ‖∞  (중심 표현).
// 가젯 자리 j 가 복호되려면 |잔차| < Q / (2 q_j) 이어야 하므로 판정 기준은 Q / (2 max_j q_j) 입니다.
// 이것은 정확성 측정일 뿐이며 보안 증명이 아닙니다.

import (
	"fmt"
	"math"
	"math/big"
	"time"

	"github.com/tuneinsight/lattigo/v6/ring"
)

// ---------------- 노이즈 0 암호화기 ----------------

// zeroSampler 는 오차를 항상 0 으로 만드는 ring.Sampler 입니다 (σ = 0 검증용).
type zeroSampler struct{ r *ring.Ring }

func (z zeroSampler) Read(p ring.Poly)               { p.Zero() }
func (z zeroSampler) ReadNew() ring.Poly             { return z.r.NewPoly() }
func (z zeroSampler) ReadAndAdd(ring.Poly)           {}
func (z zeroSampler) AtLevel(level int) ring.Sampler { return z }

// newEncryptorSigma 는 sigma = 0 이면 오차 없는 암호화기를, 아니면 기존 NewMKEncryptor 를 돌려줍니다.
func newEncryptorSigma(key *CGSWKey, sigma float64, op *MKOperator) (*MKEncryptor, error) {
	if sigma == 0 {
		e, err := NewMKEncryptor(key, 3.2, op)
		if err != nil {
			return nil, err
		}
		e.gs = zeroSampler{op.RFull}
		return e, nil
	}
	return NewMKEncryptor(key, sigma, op)
}

// ---------------- 잔차 측정 ----------------

// NoiseBound 는 R_Q, 가젯 g 의 복호 기준 Q / (2 max_j q_j) 입니다.
func (op *MKOperator) NoiseBound() *big.Int {
	return gadgetBound(op.R, op.R.Level(), big.NewInt(1))
}

// gadgetBound = scale · (r 의 소수 0..level 의 곱) / (2 · 그 중 최대 소수).
func gadgetBound(r *ring.Ring, level int, scale *big.Int) *big.Int {
	qmax := uint64(0)
	for _, s := range r.SubRings[:level+1] {
		qmax = max(qmax, s.Modulus)
	}
	b := new(big.Int).Mul(scale, prodPrimes(r, 0, level))
	return b.Quo(b, new(big.Int).SetUint64(2*qmax))
}

// prodPrimes 는 r 의 소수 from..to (양 끝 포함) 의 곱입니다 (from > to 이면 1).
func prodPrimes(r *ring.Ring, from, to int) *big.Int {
	p := big.NewInt(1)
	for l := from; l <= to; l++ {
		p.Mul(p, new(big.Int).SetUint64(r.SubRings[l].Modulus))
	}
	return p
}

// gadgetResidual 은 블록 X 의 잔차입니다. X 의 수준에 맞는 링에서 가젯 gvec 으로 비교합니다.
// keys 는 행 r (마지막 마스크 행 제외) 의 비밀키, msgs[r] 는 행 r 의 메시지 (NTT, 영값 ring.Poly{} 이면 0).
func (op *MKOperator) gadgetResidual(X GadgetBlock, gvec [][]uint64, keys, msgs []ring.Poly) *big.Int {
	r := op.ringAt(X[0][0].Level())
	last := len(keys)
	ph, gm := r.NewPoly(), r.NewPoly()
	coeffs := make([]*big.Int, r.N())
	for i := range coeffs {
		coeffs[i] = new(big.Int)
	}
	worst := new(big.Int)
	for j := range X {
		for row := 0; row < last; row++ {
			ph.Copy(X[j][row])
			r.MulCoeffsBarrettThenAdd(X[j][last], keys[row], ph)
			if msgs[row].Coeffs != nil {
				gm.Zero()
				mulRNSScalarThenAddR(r, msgs[row], gvec[j], gm)
				r.Sub(ph, gm, ph)
			}
			r.INTT(ph, ph)
			r.PolyToBigintCentered(ph, 1, coeffs)
			for _, c := range coeffs {
				if c.CmpAbs(worst) > 0 {
					worst.Abs(c)
				}
			}
		}
	}
	return worst
}

// cgswBlockResiduals 는 cGSW_t(μ) (R_Q, K 당사자) 의 블록별 잔차 (길이 K+1) 입니다.
// 기대 위상: 블록 i < K 는 μ e_i gᵀ, 블록 K 는 μ t gᵀ.
func (op *MKOperator) cgswBlockResiduals(c *CGSW, t []ring.Poly, mu ring.Poly) []*big.Int {
	K := c.Parties()
	r := op.R
	res := make([]*big.Int, K+1)
	for i := 0; i <= K; i++ {
		msgs := make([]ring.Poly, K)
		if i < K {
			msgs[i] = mu
		} else {
			for row := 0; row < K; row++ {
				msgs[row] = r.NewPoly()
				r.MulCoeffsBarrett(mu, t[row], msgs[row])
			}
		}
		res[i] = op.gadgetResidual(c.Block(i), op.Gvec, t[:K], msgs)
	}
	return res
}

// Log2Str 는 잔차를 "0" 또는 "2^x.xx" 로 표시합니다.
func Log2Str(x *big.Int) string {
	if x.Sign() == 0 {
		return "0"
	}
	return fmt.Sprintf("2^%.2f", log2Big(x))
}

// log2Big 은 log2(x) (x ≥ 1; x = 1 이면 0).
func log2Big(x *big.Int) float64 {
	f, _ := new(big.Float).SetInt(x).Float64()
	return math.Log2(f)
}

// ---------------- 테스트 1: cLEV / cGSW 확장 노이즈 ----------------

// ExtNoiseRow 는 확장 결과 한 블록의 잔차입니다: 기존 (직접 암호화), 방법1 (A), 방법2 (B).
type ExtNoiseRow struct {
	Name       string
	Base, A, B *big.Int
}

// ExtNoiseCase 는 메시지 μ 하나에 대한 결과입니다.
type ExtNoiseCase struct {
	Msg  string
	In   [2]*big.Int   // 입력 cGSW_{t_0}(μ) 의 블록 0 (= 입력 cLEV_{t_0}(μ)), 블록 1 잔차
	Rows []ExtNoiseRow // 출력 블록 0..K (0..K−1 = cLEV_t(μ), K = cGSW 마지막 블록)
}

// ExtNoiseReport 는 테스트 1 의 결과입니다.
type ExtNoiseReport struct {
	K, N, Glen                int
	LogQ, LogP0, LogP1, Sigma float64
	Bound                     *big.Int // Q/(2 q_max)
	Cases                     []ExtNoiseCase
}

// extNoiseMessages 는 μ = 0, 1, 임의의 작은 (3진) 다항식을 NTT 형식으로 돌려줍니다.
func extNoiseMessages(op *MKOperator) ([]string, []ring.Poly, error) {
	zero, one := op.RFull.NewPoly(), op.RFull.NewPoly()
	for l := range one.Coeffs {
		for n := range one.Coeffs[l] {
			one.Coeffs[l][n] = 1 // NTT 형식에서 상수 1
		}
	}
	small, err := TernaryCGSWKey(op.RFull, 1, 0) // {-1, 0, 1} 균등
	if err != nil {
		return nil, nil, err
	}
	return []string{"μ=0", "μ=1", "μ=작은 다항식"}, []ring.Poly{zero, one, small.Val[0]}, nil
}

// ExtensionNoiseTest 는 테스트 1 을 수행합니다.
//
//  1. 당사자 한 명의 키 t = (t_0..t_{K−1}) 로 기존 평가키를 만들고 압축해 방법1/방법2 의 키를 얻습니다.
//     방법1: U_0, H_Δ (→ U_i = 𝓡^i(U_0)), cGSW_{t_0}(t_r).   방법2: U_0, H_Δ^B, cGSW_{t_0}(t_r).
//  2. 메시지 μ 마다 입력 cGSW_{t_0}(μ) (R_Q, 가젯 g) 를 암호화합니다. 입력 cLEV_{t_0}(μ) 는 그 블록 0 입니다.
//  3. 입력을 방법1, 방법2 로 K차원 cLEV_t(μ), cGSW_t(μ) 로 확장합니다.
//  4. 기존: 같은 μ 를 cGSW_t(μ) 로 직접 암호화합니다 (cLEV_t(μ) 는 그 앞 K 블록).
//  5. 블록별 잔차를 비교합니다. 방법1/방법2 의 잔차가 기준 Q/(2q_max) 이상이면 오류를 돌려줍니다 (리포트는 채워서).
func ExtensionNoiseTest(sketch MKParamSketch, sigma float64) (*ExtNoiseReport, error) {
	op, K, err := setupSketch(sketch)
	if err != nil {
		return nil, err
	}
	rep := &ExtNoiseReport{K: K, N: op.R.N(), Glen: op.Glen, Sigma: sigma, Bound: op.NoiseBound()}
	rep.LogQ = log2Big(prodPrimes(op.R, 0, op.R.Level()))
	rep.LogP0 = log2Big(prodPrimes(op.RQP0, op.R.Level()+1, op.RQP0.Level()))
	rep.LogP1 = log2Big(prodPrimes(op.RFull, op.RQP0.Level()+1, op.RFull.Level()))

	key, err := TernaryCGSWKey(op.RFull, K, HW)
	if err != nil {
		return nil, err
	}
	entor, err := newEncryptorSigma(key, sigma, op)
	if err != nil {
		return nil, err
	}
	t := key.Val

	// 1. 방법1/방법2 키
	ck, err := entor.CompressEvalKey(entor.EvkEncrypt(K))
	if err != nil {
		return nil, err
	}
	ups := op.UpKeys(ck, K) // 방법1 전용 U_0..U_{K−1}

	names, msgs, err := extNoiseMessages(op)
	if err != nil {
		return nil, err
	}
	var fail error
	check := func(what string, x *big.Int) {
		if x.Cmp(rep.Bound) >= 0 && fail == nil {
			fail = fmt.Errorf("FAIL: %s 잔차 %s ≥ 기준 %s", what, Log2Str(x), Log2Str(rep.Bound))
		}
	}
	for m, mu := range msgs {
		c := ExtNoiseCase{Msg: names[m]}

		// 2. 입력 cGSW_{t_0}(μ), cLEV_{t_0}(μ) = 블록 0
		in := NewCGSW(op.R, 1, op.Glen)
		entor.CGSWEncryptPolyTo(in, mu)
		inRes := op.cgswBlockResiduals(in, t, mu)
		c.In = [2]*big.Int{inRes[0], inRes[1]}

		// 3. 확장 (블록 0..K−1 = ExtendCLEVA/B(입력 블록 0), 블록 K = 마지막 블록)
		ga, gb := NewCGSW(op.R, K, op.Glen), NewCGSW(op.R, K, op.Glen)
		op.ExtendCGSW(ga, in, ups, ck)
		op.ExtendCGSWB(gb, in, ck)

		// 4. 기존: 직접 암호화
		base := NewCGSW(op.R, K, op.Glen)
		entor.CGSWEncryptPolyTo(base, mu)
		baseRes := op.cgswBlockResiduals(base, t, mu)

		// 5. 비교
		gra, grb := op.cgswBlockResiduals(ga, t, mu), op.cgswBlockResiduals(gb, t, mu)
		for i := 0; i <= K; i++ {
			name := fmt.Sprintf("%d  cLEV C_%d", i, i)
			if i == K {
				name = fmt.Sprintf("%d  cGSW 마지막", i)
			}
			c.Rows = append(c.Rows, ExtNoiseRow{name, baseRes[i], gra[i], grb[i]})
			check(fmt.Sprintf("%s 방법1 블록 %d", c.Msg, i), gra[i])
			check(fmt.Sprintf("%s 방법2 블록 %d", c.Msg, i), grb[i])
		}
		rep.Cases = append(rep.Cases, c)
	}
	return rep, fail
}

// MaxGrowth 는 모든 메시지·블록에 걸친 (방법 잔차 − 기존 잔차) 의 최댓값 (비트) 을 돌려줍니다.
// 기존 잔차가 0 (σ = 0) 인 블록은 건너뜁니다. 비교할 블록이 없으면 ok = false.
func (rep *ExtNoiseReport) MaxGrowth() (a, b float64, ok bool) {
	a, b = math.Inf(-1), math.Inf(-1)
	for _, c := range rep.Cases {
		for _, r := range c.Rows {
			if r.Base.Sign() == 0 {
				continue
			}
			ok = true
			a = max(a, log2Big(r.A)-log2Big(r.Base))
			b = max(b, log2Big(r.B)-log2Big(r.Base))
		}
	}
	return
}

func (rep *ExtNoiseReport) String() string {
	s := "[테스트 1] 입력 cLEV_{t0}(μ), cGSW_{t0}(μ) (R_Q, 가젯 g) 를 K차원으로 확장했을 때의 잔차\n"
	s += fmt.Sprintf("K=%d  N=%d  d=%d  logQ=%.1f  logP0=%.1f  logP1=%.1f  σ=%g   복호 기준 Q/(2q_max)=%s\n",
		rep.K, rep.N, rep.Glen, rep.LogQ, rep.LogP0, rep.LogP1, rep.Sigma, Log2Str(rep.Bound))
	s += "  블록 0..K−1 = cLEV_t(μ) (입력 cLEV_{t0}(μ) 의 확장), 블록 K = cGSW_t(μ) 의 마지막 블록\n"
	s += "  기존  : cGSW_t(μ) 를 직접 암호화 (cLEV_t(μ) 는 그 앞 K 블록)\n"
	switch {
	case rep.LogP0 == 0:
		s += "  방법1 : U_i = 𝓡^i(U_0) 후 C_i = Ext_i(L)        (P 없음: 모든 키 R_Q, ModDown 없음)\n"
		s += "  방법2 : C_0 = Ext_0(L), C_i = 𝓡(C_{i−1})         (P 없음: 모든 키 R_Q, ModDown 없음)\n"
	default:
		p1 := "H_Δ ∈ QP0P1, ÷P1"
		if rep.LogP1 == 0 {
			p1 = "H_Δ ∈ QP0, P1 없음"
		}
		s += "  방법1 : U_i = 𝓡^i(U_0) (" + p1 + ") 후 C_i = Ext_i(L) (U_i ∈ QP0, ÷P0)\n"
		s += "  방법2 : C_0 = Ext_0(L) (U_0 ∈ QP0, ÷P0), C_i = 𝓡^B(C_{i−1}) (H_Δ^B ∈ QP0, ÷P0)\n"
	}
	s += "  괄호 = 기존 대비 증가 비트. [기준초과] = 복호 실패 (잔차 값은 포화되었을 수 있음)\n"

	cell := func(x *big.Int) string {
		if x.Cmp(rep.Bound) >= 0 {
			return Log2Str(x) + " [기준초과]"
		}
		return Log2Str(x)
	}
	diff := func(x, base *big.Int) string {
		if base.Sign() == 0 || x.Sign() == 0 {
			return cell(x)
		}
		return fmt.Sprintf("%s (%+.2f)", cell(x), log2Big(x)-log2Big(base))
	}
	row := func(name, a, b, c string) string { return fmt.Sprintf("    %-16s %-12s %-22s %s\n", name, a, b, c) }
	for _, c := range rep.Cases {
		s += fmt.Sprintf("\n  %s   입력 cLEV_{t0} (= cGSW_{t0} 블록 0) %s,  cGSW_{t0} 블록 1 %s\n",
			c.Msg, Log2Str(c.In[0]), Log2Str(c.In[1]))
		s += row("블록", "기존", "방법1", "방법2")
		for _, r := range c.Rows {
			s += row(r.Name, cell(r.Base), diff(r.A, r.Base), diff(r.B, r.Base))
		}
	}
	return s
}

// ---------------- 테스트 2: MGSW 확장 ----------------

// mgswResidual 은 MGSW 의 결합 복호 잔차입니다 (checkMGSW 와 같은 기대값).
//
//	basket 0, 자리 j: JointDecrypt = g_j·m,   basket i ≥ 1: JointDecrypt = g_j·m·jointkey_i
func (op *MKOperator) mgswResidual(jd *JointDecryptor, m *MGSW, mu uint64) *big.Int {
	r := op.R
	coeffs := make([]*big.Int, r.N())
	for i := range coeffs {
		coeffs[i] = new(big.Int)
	}
	c := make([]uint64, len(r.SubRings))
	exp := r.NewPoly()
	worst := new(big.Int)
	for i := range m.Basket {
		for j := 0; j < op.Glen; j++ {
			for l, s := range r.SubRings {
				c[l] = mulmod(op.Gvec[j][l], mu%s.Modulus, s.Modulus)
			}
			exp.Zero()
			if i == 0 {
				op.addRNSScalar(exp, c)
			} else {
				op.mulRNSScalarThenAdd(jd.JointKey[i-1], c, exp)
			}
			p := jd.JointDecrypt(m.Basket[i].Stack[j])
			r.Sub(p, exp, p)
			r.INTT(p, p)
			r.PolyToBigintCentered(p, 1, coeffs)
			for _, x := range coeffs {
				if x.CmpAbs(worst) > 0 {
					worst.Abs(x)
				}
			}
		}
	}
	return worst
}

// MGSWExtRow 는 당사자 idx 의 cGSW 를 MGSW 로 확장한 결과입니다.
type MGSWExtRow struct {
	Idx                  int
	Orig, B, AB          *big.Int // MGSW 잔차 (모든 basket, 자리의 최댓값): 원본, 방법2, 방법1+2
	OrigErr, BErr, ABErr error    // checkMGSW 실패 (nil 이면 정상 복호)
}

// MGSWExtReport 는 테스트 2 의 결과입니다.
type MGSWExtReport struct {
	K, N, Glen, GlenH         int
	LogQ, LogP0, LogP1, Sigma float64
	Msg                       uint64
	Bound                     *big.Int // Q/(2 q_max)
	KeyOrig, KeyB, KeyAB      KeySize  // 당사자 1명이 MGSW 확장에 쓰는 평가키 크기
	TimeOrig, TimeB, TimeAB   time.Duration
	TimeABDec                 time.Duration // 방법1+2: K 당사자의 cLEV_t(t_h) 복원 (확장 전 1회)
	Rows                      []MGSWExtRow
}

// MGSWExtensionTest 는 테스트 2 를 수행합니다.
//
//  1. K 당사자마다 키 t^{(p)}, 평가키 (EvkEncrypt, R_{QP_0}, 가젯 P_0·g), 방법2 키 (CompressEvalKey 로 추출/생성:
//     cLEV_{t_0}(t_h), U_0, H_Δ^B, 모두 R_{QP_0}) 를 만듭니다.
//  2. 당사자마다 사용자 암호문 ct = cGSW(μ = 1) 을 R_{QP_0} (가젯 P_0·g) 에서 암호화해 Shrink 합니다.
//     MGSWExtend 는 ct 도 GSW 피연산자로 곱하므로 (HoistedVectorExtProd(accknext, ·, ct, k), VectorExtProd(acci, acci, ct)),
//     ct 가 QP_0 이면 그 곱도 평가키 곱과 같이 ModUp → QP_0 곱 → ÷P_0 이 됩니다 (HoistedVectorExtProd 의 isKS 경로).
//     R_Q 에 두면 D(x)·e_ct (분해 숫자 ≈ q_j) 가 나뉘지 않아 이 항이 잔차를 지배합니다.
//  3. 원본: 평가키를 Shrink 한 뒤 기존 MGSWExtend (평가키 곱은 ModUp → QP_0 곱 → ÷P_0).
//     방법2: MGSWExtendB (평가키 곱을 cLEV_{t_0}(t_h), U_0, H_Δ^B 의 차례 적용으로 대신, 각 곱 후 ÷P_0).
//     방법1+2: DecompressCLEVAB 로 cLEV_{t_0}(t_h) (QP_0) 를 QP_0 에서 cLEV_t(t_h) 로 확장 (C_0 = Ext_0 (U_0^H),
//     C_i = 𝓡(C_{i−1}) (H_Δ), 둘 다 QP_0P_1 에서 곱한 뒤 ÷P_1) 한 뒤, Shrink 해서 기존 MGSWExtend (÷P_0).
//  4. 당사자별 MGSW 잔차와 복호 (checkMGSW) 를 비교합니다. 복호 실패가 있으면 오류를 돌려줍니다 (리포트는 채워서).
func MGSWExtensionTest(sketch MKParamSketch, sigma float64) (*MGSWExtReport, error) {
	op, K, err := setupSketch(sketch)
	if err != nil {
		return nil, err
	}
	d := op.Glen
	rep := &MGSWExtReport{K: K, N: op.R.N(), Glen: d, GlenH: op.GlenH, Sigma: sigma, Msg: 1, Bound: op.NoiseBound()}
	rep.LogQ = log2Big(prodPrimes(op.R, 0, op.R.Level()))
	rep.LogP0 = log2Big(prodPrimes(op.RQP0, op.R.Level()+1, op.RQP0.Level()))
	rep.LogP1 = log2Big(prodPrimes(op.RFull, op.RQP0.Level()+1, op.RFull.Level()))

	keys := make([]*CGSWKey, K)
	evks := make([]*EvalKey, K)
	cks := make([]*CompressedEvalKey, K)
	cts := make([]*CGSW, K)
	one := op.RFull.NewPoly() // 상수 1 (NTT 형식)
	for l := range one.Coeffs {
		for n := range one.Coeffs[l] {
			one.Coeffs[l][n] = rep.Msg
		}
	}
	for p := 0; p < K; p++ {
		if keys[p], err = TernaryCGSWKey(op.RFull, K, HW); err != nil {
			return nil, err
		}
		entor, err := newEncryptorSigma(keys[p], sigma, op)
		if err != nil {
			return nil, err
		}
		evks[p] = entor.EvkEncrypt(K)
		if cks[p], err = entor.CompressEvalKey(evks[p]); err != nil { // Shrink 전에 추출 (복사본)
			return nil, err
		}
		if p == 0 {
			// 원본: cLEV_t(t_h) (h = 0..K−1) = G_h 의 앞 K 블록, K·K(K+1)d 원소 (QP_0)
			var orig []GadgetBlock
			for _, g := range evks[p].Vals {
				for i := 0; i < K; i++ {
					orig = append(orig, g.Block(i))
				}
			}
			rep.KeyOrig = op.blocksSize(orig...)
			rep.KeyB = op.SizeMGSWB(cks[p])   // U_0, H_Δ^B (K+1)d 씩 + V_h (h ≥ 1) 2(K−1)d, 모두 QP_0
			rep.KeyAB = op.SizeMGSWAB(cks[p]) // V_h (h ≥ 0) 2Kd (QP_0) + U_0^H, H_Δ (K+1)d' 씩 (QP_0P_1)
		}
		cts[p] = NewCGSW(op.ksRing(), K, d) // P_0 가 있으면 R_{QP_0}, 가젯 P_0·g
		entor.CGSWEncryptPolyTo(cts[p], one)
		cts[p].Shrink(p + 1)
		evks[p].Shrink(p + 1)
	}
	jd := NewJointDecryptor(keys, op)

	// 방법1+2: 서버가 압축키에서 cLEV_t(t_h) ∈ R_{QP_0} 를 미리 복원 (확장 전 1회)
	evksAB := make([]*EvalKey, K)
	t0 := time.Now()
	for p := range evksAB {
		evksAB[p] = op.DecompressCLEVAB(cks[p])
		evksAB[p].Shrink(p + 1)
	}
	rep.TimeABDec = time.Since(t0)

	var fail error
	for idx := 1; idx <= K; idx++ {
		row := MGSWExtRow{Idx: idx}
		mo, mb, mab := NewMGSW(op.R, K, d), NewMGSW(op.R, K, d), NewMGSW(op.R, K, d)

		t0 := time.Now()
		op.MGSWExtend(mo, cts[idx-1], idx, evks)
		rep.TimeOrig += time.Since(t0)
		t0 = time.Now()
		op.MGSWExtendB(mb, cts[idx-1], idx, cks)
		rep.TimeB += time.Since(t0)
		t0 = time.Now()
		op.MGSWExtend(mab, cts[idx-1], idx, evksAB)
		rep.TimeAB += time.Since(t0)

		row.Orig, row.B, row.AB = op.mgswResidual(jd, mo, rep.Msg), op.mgswResidual(jd, mb, rep.Msg), op.mgswResidual(jd, mab, rep.Msg)
		row.OrigErr = checkMGSW(op, jd, mo, rep.Msg, K, fmt.Sprintf("원본 MGSW 확장 (당사자 %d)", idx))
		row.BErr = checkMGSW(op, jd, mb, rep.Msg, K, fmt.Sprintf("방법2 MGSW 확장 (당사자 %d)", idx))
		row.ABErr = checkMGSW(op, jd, mab, rep.Msg, K, fmt.Sprintf("방법1+2 MGSW 확장 (당사자 %d)", idx))
		for _, e := range []error{row.OrigErr, row.BErr, row.ABErr} {
			if e != nil && fail == nil {
				fail = e
			}
		}
		rep.Rows = append(rep.Rows, row)
	}
	return rep, fail
}

// MaxGrowth 는 당사자별 (방법 잔차 − 원본 잔차) 의 최댓값 (비트) 입니다: 방법2, 방법1+2. 잔차가 0 인 당사자는 건너뜁니다.
func (rep *MGSWExtReport) MaxGrowth() (b, ab float64, ok bool) {
	b, ab = math.Inf(-1), math.Inf(-1)
	for _, r := range rep.Rows {
		if r.Orig.Sign() == 0 || r.B.Sign() == 0 || r.AB.Sign() == 0 {
			continue
		}
		ok = true
		b = max(b, log2Big(r.B)-log2Big(r.Orig))
		ab = max(ab, log2Big(r.AB)-log2Big(r.Orig))
	}
	return
}

func (rep *MGSWExtReport) String() string {
	s := "[테스트 2] MGSW 확장: 당사자 idx 의 cGSW(μ=1) → K 당사자 MGSW (기존 crsless MGSWExtend)\n"
	if rep.LogP0 > 0 {
		s += "  사용자 암호문 ct 도 QP0 (가젯 P0·g) 에서 생성: ct 와의 곱도 ModUp → QP0 곱 → ÷P0\n"
	}
	s += fmt.Sprintf("K=%d  N=%d  d=%d  d'=%d  logQ=%.1f  logP0=%.1f  logP1=%.1f  σ=%g   복호 기준 Q/(2q_max)=%s\n",
		rep.K, rep.N, rep.Glen, rep.GlenH, rep.LogQ, rep.LogP0, rep.LogP1, rep.Sigma, Log2Str(rep.Bound))
	ks, ks1 := "÷P0", "÷P1"
	if rep.LogP0 == 0 {
		ks = "P0 없음"
	}
	if rep.LogP1 == 0 {
		ks1 = "P1 없음"
	}
	s += fmt.Sprintf("  원본    : 평가키 cLEV_t(t_h) ∈ QP0 와 곱 (%s)\n", ks)
	s += fmt.Sprintf("  방법2   : cLEV_t0(t_h) → U_0 (Ext_0) → H_Δ^B (𝓡) 를 acc 에 차례로 적용 (모두 QP0, 각 곱 후 %s)\n", ks)
	s += "  방법1+2 : cLEV_t0(t_h) ∈ QP0 를 QP0 에서 C_0 = Ext_0 (U_0^H ∈ QP0P1), C_i = 𝓡(C_{i−1}) (H_Δ ∈ QP0P1) 로\n"
	s += fmt.Sprintf("            cLEV_t(t_h) ∈ QP0 로 복원 (각 곱 후 %s) → 원본 MGSWExtend (%s)\n", ks1, ks)
	size := func(k KeySize) string { return fmt.Sprintf("%4d 원소 (%6.1f MB)", k.Polys, k.Theory/1e6) }
	s += "  평가키 (당사자 1명, MGSW 확장에 쓰는 것)\n"
	s += "    원본    " + size(rep.KeyOrig) + "   cLEV_t(t_h) h<K: K·K(K+1)d, QP0\n"
	s += "    방법2   " + size(rep.KeyB) + "   U_0, H_Δ^B (K+1)d 씩 + cLEV_t0(t_h) h≥1 2(K−1)d, 모두 QP0\n"
	s += "    방법1+2 " + size(rep.KeyAB) + "   cLEV_t0(t_h) h≥0 2Kd (QP0) + U_0^H, H_Δ (K+1)d' 씩 (QP0P1)\n"
	s += "  괄호 = 원본 대비 증가 비트\n"
	stat := func(e error) string {
		if e != nil {
			return "실패"
		}
		return "정상"
	}
	diff := func(x, base *big.Int) string {
		if base.Sign() == 0 || x.Sign() == 0 {
			return Log2Str(x)
		}
		return fmt.Sprintf("%s (%+.2f)", Log2Str(x), log2Big(x)-log2Big(base))
	}
	row := func(a, b, c, d, e string) string {
		return fmt.Sprintf("    %-8s %-10s %-18s %-18s %s\n", a, b, c, d, e)
	}
	s += row("당사자", "원본", "방법2", "방법1+2", "복호 (원본/방법2/방법1+2)")
	for _, r := range rep.Rows {
		s += row(fmt.Sprintf("idx=%d", r.Idx), Log2Str(r.Orig), diff(r.B, r.Orig), diff(r.AB, r.Orig),
			stat(r.OrigErr)+"/"+stat(r.BErr)+"/"+stat(r.ABErr))
	}
	ms := func(t time.Duration) time.Duration { return t.Round(time.Millisecond) }
	s += fmt.Sprintf("  시간 (K 당사자 MGSW 확장 합)  원본 %v   방법2 %v   방법1+2 %v (+ K 당사자 키 복원 %v, 1회)\n",
		ms(rep.TimeOrig), ms(rep.TimeB), ms(rep.TimeAB), ms(rep.TimeABDec))
	return s
}
