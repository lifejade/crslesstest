package mkfhe

// 평가키 압축 / 서버 측 복원 (신규, 원본 Julia 에 대응 함수 없음).
//
// 표기 (명세와 동일, 차원 인덱스는 0부터):
//   t = (t_0..t_{K-1}) = CGSWKey.Val,  S = [I_K | t]
//   열 벡터 (B; A) = Tensor (b_0..b_{K-1}, a),  위상 S·x = b_r + a·t_r
//   G_h = EvalKey.Vals[h] = cGSW_t(t_h),  블록 G_h^{[i]} = Stack[i*Glen : (i+1)*Glen]
//
// 압축키 ek_comp = (U_0, H_Δ, H_Δ^B, U_0^H, V_h, W_h).
//
// Special modulus (신규, operator.go 참고):
//   U_0, V_h, W_h ∈ R_{QP_0}, 가젯 P_0·g (d = len(Q) 열)          — 평가키 G_h 에서 추출
//   H_Δ   ∈ R_{QP_0P_1}, 가젯 P_1·g' (d' = len(Q)+len(P_0) 열)     — Method A, 방법1+2 용, 클라이언트가 새로 암호화
//   H_Δ^B ∈ R_{QP_0},    가젯 P_0·g  (d 열)                        — Method B 용 (P_0 만 사용), 새로 암호화
//   U_0^H ∈ R_{QP_0P_1}, 가젯 P_1·g' (d' 열)                       — 방법1+2 용 (cGSW_t(t_0) 블록 0), 새로 암호화
// 복원의 입력/출력은 R_Q (가젯 g) 의 암호문이고, QP_0 키와의 곱은 모두 ModUp → 곱 → P_0 ModDown 키스위칭입니다.
//   Method A: U_{i+1} = 𝓡(U_i) 는 QP_0 에서 H_Δ 로 (P_1 ModDown), 확장 Ext_i 는 U_i 로 (P_0 ModDown).
//   Method B: C_{i+1} = 𝓡^B(C_i) 는 R_Q 에서 H_Δ^B 로 (P_0 ModDown). P_1 을 쓰지 않습니다.
//   방법1+2 (MGSW 확장용): V_h (R_{QP_0}) 를 QP_0 에 둔 채 C_0 = Ext_0 (U_0^H), C_{i+1} = 𝓡(C_i) (H_Δ) 로
//     cLEV_t(t_h) ∈ R_{QP_0} 를 만들고 (모두 P_1 ModDown), 기존 MGSWExtend 가 그대로 씁니다 (P_0 ModDown).

import (
	"bytes"
	"fmt"
	"math"

	"github.com/tuneinsight/lattigo/v6/ring"
)

// GadgetBlock 은 가젯 블록 하나 ((rows)×d 행렬) 를 d 개의 열 Tensor 로 보관합니다.
// cGSW 블록이면 각 열이 K+1 개, 1차원 cLEV 이면 2 개 (b, a) 다항식입니다.
type GadgetBlock []Tensor

func NewGadgetBlock(r *ring.Ring, rows, glen int) GadgetBlock {
	b := make(GadgetBlock, glen)
	for j := range b {
		b[j] = NewTensor(r, rows)
	}
	return b
}

// Block 은 G^{[i]} (i = 0..K) 의 뷰를 돌려줍니다 (데이터 공유).
func (c *CGSW) Block(i int) GadgetBlock {
	return GadgetBlock(c.Stack[i*c.Glen : (i+1)*c.Glen])
}

func (b GadgetBlock) copyNew() GadgetBlock {
	out := make(GadgetBlock, len(b))
	for j, col := range b {
		out[j] = make(Tensor, len(col))
		for r := range col {
			out[j][r] = *col[r].CopyNew()
		}
	}
	return out
}

// CompressedEvalKey = ek_comp.
type CompressedEvalKey struct {
	K, Glen int
	U0      GadgetBlock // G_0^{[0]}
	HDelta  GadgetBlock // S·H_Δ = P_1·g'·(t − Πt) (R_{QP_0P_1}, GlenH 열). Method A 용
	// HDeltaB: S·H_Δ^B = P_0·g·(t − Πt) (R_{QP_0}, Glen 열). Method B 용 (P_0 가 있을 때만, 없으면 nil 이고 B 도 H_Δ 사용)
	HDeltaB GadgetBlock
	// U0H: S·U_0^H = P_1·g'·t_0 e_0 (R_{QP_0P_1}, GlenH 열) = cGSW_t(t_0) 의 블록 0 을 H_Δ 와 같은 수준·가젯으로. 방법1+2 용
	U0H GadgetBlock
	V   []GadgetBlock // V[h] = cLEV_{t_0}(t_h) (2 행), h = 1..K−1. V[0] 은 nil (U0와 동일)
	// W[h] = cLEV_{t_0}(t_0·t_h) = G_h^{[K]} 의 (첫 행, 마지막 행), h = 0..K−1 (신규, 복원용).
	// (V_h; W_h) 가 1차원 cGSW_{t_0}(t_h) 이며, ExtendCGSW 의 입력이 됩니다.
	W []GadgetBlock
}

// CGSW0 은 1차원 cGSW_{t_0}(t_h) = (V_h; W_h) 를 돌려줍니다 (데이터 공유, Parties() = 1).
func (ck *CompressedEvalKey) CGSW0(h int) *CGSW {
	st := make([]Tensor, 0, 2*ck.Glen)
	st = append(st, ck.CLEV(h)...)
	st = append(st, ck.W[h]...)
	return &CGSW{Glen: ck.Glen, Stack: st}
}

// blocks 는 직렬화/원소 수 계산에 쓰는 압축키의 모든 블록 (V_0 = U_0 의 뷰는 제외).
func (ck *CompressedEvalKey) blocks() []GadgetBlock {
	b := []GadgetBlock{ck.U0, ck.HDelta}
	for _, x := range []GadgetBlock{ck.HDeltaB, ck.U0H} {
		if x != nil {
			b = append(b, x)
		}
	}
	b = append(b, ck.V[1:]...)
	return append(b, ck.W...)
}

// CLEV 는 V_h 를 돌려줍니다. h = 0 이면 U_0 의 첫 행과 마지막 행을 공유하는 뷰입니다.
func (ck *CompressedEvalKey) CLEV(h int) GadgetBlock {
	if h != 0 {
		return ck.V[h]
	}
	v := make(GadgetBlock, ck.Glen)
	for j := range v {
		v[j] = Tensor{ck.U0[j][0], ck.U0[j][ck.K]}
	}
	return v
}

// NumPolys 는 압축키 전체의 환 원소 개수 ((K+1)d + (K+1)d' [+ (K+1)d (H_Δ^B)] + (K+1)d' (U_0^H) + 2(K−1)d + 2Kd).
func (ck *CompressedEvalKey) NumPolys() int {
	n := 0
	for _, b := range ck.blocks() {
		for _, col := range b {
			n += len(col)
		}
	}
	return n
}

// MarshalBinary 는 압축키의 모든 다항식을 Lattigo Poly 직렬화로 이어 붙입니다 (실측 통신량용).
func (ck *CompressedEvalKey) MarshalBinary() ([]byte, error) {
	var buf bytes.Buffer
	for _, b := range ck.blocks() {
		for _, col := range b {
			for _, p := range col {
				if _, err := p.WriteTo(&buf); err != nil {
					return nil, err
				}
			}
		}
	}
	return buf.Bytes(), nil
}

// EvalKeyMarshalBinary 는 기존 EvalKey 전체를 같은 방식으로 직렬화합니다 (비교용).
func EvalKeyMarshalBinary(evk *EvalKey) ([]byte, error) {
	var buf bytes.Buffer
	for _, c := range evk.Vals {
		for _, col := range c.Stack {
			for _, p := range col {
				if _, err := p.WriteTo(&buf); err != nil {
					return nil, err
				}
			}
		}
	}
	return buf.Bytes(), nil
}

// CompressEvalKey 는 기존 KeyGen 결과 (Shrink 되지 않은 K 당사자 EvalKey, R_{QP_0}) 에서 U_0, V_h 를 추출하고,
// H_Δ, U_0^H (R_{QP_0P_1}) 와 H_Δ^B (R_{QP_0}) 는 e 의 비밀키로 새로 암호화합니다. (가젯이 달라 G_h 블록으로는 만들 수 없음)
func (e *MKEncryptor) CompressEvalKey(evk *EvalKey) (*CompressedEvalKey, error) {
	op := e.Op
	K := len(evk.Vals)
	for h, c := range evk.Vals {
		if c.Parties() != K || c.Glen != op.Glen || len(c.Stack) != (K+1)*op.Glen {
			return nil, fmt.Errorf("CompressEvalKey: G_%d 차원 불일치 (Shrink 전 키가 필요)", h)
		}
		if c.Stack[0][0].Level() != op.RQP0.Level() {
			return nil, fmt.Errorf("CompressEvalKey: G_%d 가 R_{QP_0} 수준이 아닙니다 (EvkEncrypt 로 생성)", h)
		}
	}
	ck := &CompressedEvalKey{
		K: K, Glen: op.Glen,
		U0:     evk.Vals[0].Block(0).copyNew(),
		HDelta: e.HDeltaEncrypt(K),
		U0H:    e.U0HEncrypt(K),
		V:      make([]GadgetBlock, K),
		W:      make([]GadgetBlock, K),
	}
	if op.P0Len > 0 {
		ck.HDeltaB = e.HDeltaBEncrypt(K)
	}
	// W_h = G_h^{[K]} 의 첫 행 (b_0) 과 마지막 행 (a): 위상 b_0 + a t_0 = P_0 g t_h t_0
	for h := 0; h < K; h++ {
		blk := evk.Vals[h].Block(K)
		ck.W[h] = make(GadgetBlock, op.Glen)
		for j := range ck.W[h] {
			ck.W[h][j] = Tensor{*blk[j][0].CopyNew(), *blk[j][K].CopyNew()}
		}
	}
	// V_h = G_h^{[0]} 의 첫 행 (b_0) 과 마지막 행 (a)
	for h := 1; h < K; h++ {
		blk := evk.Vals[h].Block(0)
		ck.V[h] = make(GadgetBlock, op.Glen)
		for j := range ck.V[h] {
			ck.V[h][j] = Tensor{*blk[j][0].CopyNew(), *blk[j][K].CopyNew()}
		}
	}
	return ck, nil
}

// blockMulDecThenAdd: acc += X · D_g(·)  (dec 는 이미 분해된 다항식, 링 r 에서).
func blockMulDecThenAdd(r *ring.Ring, acc Tensor, X GadgetBlock, dec []ring.Poly) {
	for j := range X {
		for row := range acc {
			r.MulCoeffsBarrettThenAdd(dec[j], X[j][row], acc[row])
		}
	}
}

// rStepWith 는 𝓡(X) = (Π B_X; A_X) − ModDown(H · D(A_X)) 를 dst 에 씁니다. (Π b)_i = b_{(i−1) mod K}.
// X, dst 는 링 rx, H 는 링 rh (rx 위에 special modulus 를 붙인 것). A_X 를 rx 의 소수 ndig 개로 분해해
// rh 로 ModUp 한 뒤 H 와 곱하고, down 으로 rx 로 ModDown 합니다 (down 이 nil 이면 rh = rx 이고 ModDown 없음).
// dst 와 X 는 겹치면 안 됩니다. buf 가 nil 이면 작업 버퍼를 새로 만듭니다.
func (op *MKOperator) rStepWith(dst, X, H GadgetBlock, rx, rh *ring.Ring, ndig int, down func(dst, src Tensor), buf *rBuf) {
	K := len(X[0]) - 1
	if buf == nil {
		buf = newRBuf(rx, rh, ndig, K+1, down != nil)
	}
	dec, tmp, sub := buf.dec, buf.tmp[:K+1], buf.sub[:K+1]
	op.Count.RStep++
	for j := range X {
		op.decomposeTo(dec, X[j][K], ndig)
		tmp.Zero()
		blockMulDecThenAdd(rh, tmp, H, dec)
		op.Count.Decomp++
		op.Count.GadgetMul++
		if down != nil {
			down(sub, tmp)
		}
		for i := 0; i < K; i++ {
			rx.Sub(X[j][(i-1+K)%K], sub[i], dst[j][i])
		}
		rx.Sub(X[j][K], sub[K], dst[j][K])
	}
}

// rBuf 는 rStepWith 의 작업 버퍼입니다.
type rBuf struct {
	dec      []ring.Poly // rh 수준, ndig 개
	tmp, sub Tensor      // tmp: rh 수준, sub: rx 수준 (ModDown 없으면 tmp 와 같음)
}

func newRBuf(rx, rh *ring.Ring, ndig, rows int, down bool) *rBuf {
	b := &rBuf{dec: NewTensor(rh, ndig), tmp: NewTensor(rh, rows)}
	b.sub = b.tmp
	if down {
		b.sub = NewTensor(rx, rows)
	}
	return b
}

// UpKeyStep 은 Method A 의 𝓡: X, dst ∈ R_{QP_0}, H_Δ ∈ R_{QP_0P_1}.
// A_X 를 QP_0 의 모든 소수로 분해해 H_Δ 와 곱한 뒤 P_1 로 ModDown 합니다 (P_1 이 없으면 ModDown 없음).
func (op *MKOperator) UpKeyStep(dst, X, hDelta GadgetBlock) {
	var down func(dst, src Tensor)
	if op.P1Len > 0 {
		down = op.modDownP1
	}
	op.rStepWith(dst, X, hDelta, op.RQP0, op.RFull, op.GlenH, down, nil)
}

// RStepB 는 Method B 의 𝓡: X, dst ∈ R_Q (가젯 g 의 암호문 블록), H_Δ^B ∈ R_{QP_0}.
// A_X 를 Q 숫자로 분해 (QP_0 로 ModUp) 해 H_Δ^B 와 곱한 뒤 P_0 로 ModDown 합니다.
// P_0 가 없으면 (H_Δ^B = nil) 모두 R_Q 이므로 H_Δ 로 UpKeyStep 과 같은 식을 씁니다.
func (op *MKOperator) RStepB(dst, X GadgetBlock, ck *CompressedEvalKey) {
	op.rStepB(dst, X, ck, nil)
}

// rStepB 는 RStepB 에 작업 버퍼를 줄 수 있는 판입니다 (buf 는 newRBufB 로 만듭니다).
func (op *MKOperator) rStepB(dst, X GadgetBlock, ck *CompressedEvalKey, buf *rBuf) {
	H, rx, rh, ndig, down := op.rStepBArgs(ck)
	op.rStepWith(dst, X, H, rx, rh, ndig, down, buf)
}

// rStepBArgs 는 방법2 𝓡 의 (키, 입력 링, 키 링, 분해 숫자 수, ModDown) 입니다.
func (op *MKOperator) rStepBArgs(ck *CompressedEvalKey) (GadgetBlock, *ring.Ring, *ring.Ring, int, func(dst, src Tensor)) {
	if ck.HDeltaB == nil { // P_0 없음: UpKeyStep 과 같은 식 (모두 R_Q)
		var down func(dst, src Tensor)
		if op.P1Len > 0 {
			down = op.modDownP1
		}
		return ck.HDelta, op.RQP0, op.RFull, op.GlenH, down
	}
	return ck.HDeltaB, op.R, op.RQP0, op.Glen, op.modDownP0
}

func (op *MKOperator) newRBufB(ck *CompressedEvalKey) *rBuf {
	_, rx, rh, ndig, down := op.rStepBArgs(ck)
	return newRBuf(rx, rh, ndig, ck.K+1, down != nil)
}

// UpKeys 는 U_i = R^i(U_0), i = 0..depth−1 을 만듭니다 (보통 depth = K). U_0 은 복사본. 모두 R_{QP_0}.
func (op *MKOperator) UpKeys(ck *CompressedEvalKey, depth int) []GadgetBlock {
	ups := make([]GadgetBlock, depth)
	ups[0] = ck.U0.copyNew()
	for i := 1; i < depth; i++ {
		ups[i] = NewGadgetBlock(op.RQP0, ck.K+1, op.Glen)
		op.UpKeyStep(ups[i], ups[i-1], ck.HDelta)
	}
	return ups
}

// ---------------- 복원: cGSW_{t_0}(μ) → cGSW_t(μ) ----------------
//
// 입력 X = cGSW_{t_0}(μ) (1차원, R_Q, 가젯 g): 블록 0 = cLEV_{t_0}(μ), 블록 1 = cLEV_{t_0}(μ t_0).
// 출력 Ĉ = cGSW_t(μ) (K차원, R_Q, 가젯 g). 키 (U_i, H_Δ^B, cGSW_{t_0}(t_r)) 는 R_{QP_0}, 가젯 P_0·g.
//
//	Ext_i(b, a) = (e_i b; 0) + ModDown_{P_0}(U_i · D_g(a))      (D_g(a) 는 QP_0 로 ModUp)
//	  위상: b e_i + (P_0 t_0 a e_i + E_U D_g(a)) / P_0 = (b + a t_0) e_i + E_U D_g(a)/P_0 + (반올림)
//	W_0 = X^{(1)},  W_r = ModDown_{P_0}(D_g(X^{(0)}) · cGSW_{t_0}(t_r))   (r ≥ 1)    위상 μ t_r gᵀ
//
// 키 노이즈는 모두 1/P_0 로 줄어들고, 남는 것은 입력 노이즈와 ModDown 반올림입니다.
// P_0 가 없으면 키도 R_Q 이고 ModDown 은 생략됩니다.

// newKSBuf 는 extendSlotThenAdd 의 작업 버퍼입니다 (입력 R_Q, 키 R_{QP_0}, Q 숫자 d 개).
func (op *MKOperator) newKSBuf(rows int) *rBuf {
	return newRBuf(op.R, op.RQP0, op.Glen, rows, op.P0Len > 0)
}

// extendSlotThenAdd 는 acc (R_Q, K+1 행) += Ext_i(b, a) = (e_i b; 0) + ModDown_{P_0}(U · D_g(a)) 입니다.
// b, a ∈ R_Q, U ∈ R_{QP_0} (위상 P_0 t_0 e_i gᵀ).
func (op *MKOperator) extendSlotThenAdd(acc Tensor, b, a ring.Poly, U GadgetBlock, i int, buf *rBuf) {
	var down func(dst, src Tensor)
	if op.P0Len > 0 {
		down = op.modDownP0
	}
	op.extendSlotWith(acc, b, a, U, i, op.R, op.RQP0, op.Glen, down, buf)
}

// extendSlotWith 는 extendSlotThenAdd 를 rStepWith 와 같은 인자로 일반화한 것입니다:
// acc, b, a 는 링 rx, U 는 링 rh (위상 P·t_0 e_i g_rxᵀ, P 는 rh 에서 rx 위에 붙은 special modulus).
// a 를 rx 의 소수 ndig 개로 분해해 rh 로 ModUp → U 와 곱 → down 으로 rx 로 ModDown 한 뒤 acc 에 더합니다.
func (op *MKOperator) extendSlotWith(acc Tensor, b, a ring.Poly, U GadgetBlock, i int, rx, rh *ring.Ring, ndig int, down func(dst, src Tensor), buf *rBuf) {
	rx.Add(acc[i], b, acc[i])
	op.decomposeTo(buf.dec, a, ndig)
	tmp := buf.tmp[:len(acc)]
	tmp.Zero()
	blockMulDecThenAdd(rh, tmp, U, buf.dec)
	add := tmp
	if down != nil {
		add = buf.sub[:len(acc)]
		down(add, tmp)
	}
	for r := range acc {
		rx.Add(acc[r], add[r], acc[r])
	}
	op.Count.Decomp++
	op.Count.GadgetMul++
}

// extProdCol 은 cLEV 열 v (R_Q, (b, a)) 와 1차원 cGSW 키 X (R_{QP_0}) 의 외부곱
// res = ModDown_{P_0}(D_g(v)·X) (R_Q) 입니다 (HoistedVectorExtProd 의 키스위칭 경로).
func (op *MKOperator) extProdCol(res, v Tensor, X *CGSW) {
	op.VectorExtProd(res, v, X, math.MaxInt)
	op.Count.Decomp += 2
	op.Count.GadgetMul += 2
}

// wCol 은 W_r 의 열 j (R_Q, 2 행) 를 res 에 씁니다: r = 0 이면 X^{(1)} 의 열, 아니면 D_g(X^{(0)} 열)·cGSW_{t_0}(t_r).
func (op *MKOperator) wCol(res Tensor, X *CGSW, ck *CompressedEvalKey, r, j int) Tensor {
	if r == 0 {
		return X.Block(1)[j]
	}
	op.extProdCol(res, X.Block(0)[j], ck.CGSW0(r))
	return res
}

// InputCGSW 는 복원의 입력 cGSW_{t_0}(t_h) 를 R_Q 에서 돌려줍니다: 압축키의 (V_h; W_h) (R_{QP_0}) 를 P_0 로 ModDown.
// P_0 가 없으면 (V_h; W_h) 그대로입니다 (데이터 공유).
func (op *MKOperator) InputCGSW(ck *CompressedEvalKey, h int) *CGSW {
	src := ck.CGSW0(h)
	if op.P0Len == 0 {
		return src
	}
	dst := NewCGSW(op.R, 1, ck.Glen)
	for j := range src.Stack {
		op.modDownP0(dst.Stack[j], src.Stack[j])
	}
	return dst
}

func (op *MKOperator) checkInput(name string, dst, X *CGSW, ck *CompressedEvalKey) int {
	K, glen := dst.Parties(), op.Glen
	if X.Parties() != 1 || len(X.Stack) != 2*glen || len(dst.Stack) != (K+1)*glen || K != ck.K {
		panic(name + ": 차원이 맞지 않습니다")
	}
	if op.isKS(X) || op.isKS(dst) {
		panic(name + ": 입력과 출력은 R_Q 수준이어야 합니다")
	}
	return K
}

// ---------------- Method A (Key-first) ----------------

// ExtendCLEVA 는 1차원 cLEV_{t_0}(μ) = L (R_Q) 을 K차원 cLEV_t(μ) = [C_0|…|C_{K−1}] (R_Q) 로 확장합니다.
// C_i = Ext_i(L),  ups = U_0..U_{K−1} (UpKeys 로 미리 복원, R_{QP_0}).
func (op *MKOperator) ExtendCLEVA(dst []GadgetBlock, L GadgetBlock, ups []GadgetBlock) {
	buf := op.newKSBuf(len(dst) + 1)
	for i := range dst {
		for j := range dst[i] {
			dst[i][j].Zero()
			op.extendSlotThenAdd(dst[i][j], L[j][0], L[j][1], ups[i], i, buf)
		}
	}
}

// ExtendCGSW 는 1차원 cGSW_{t_0}(μ) = X (R_Q) 를 K차원 cGSW_t(μ) 로 확장해 dst (R_Q) 에 씁니다 (Method A).
// 블록 i < K: Ext_i(X^{(0)}),  블록 K: Σ_r Ext_r(W_r).  ups = U_0..U_{K−1}, ck 의 cGSW_{t_0}(t_r) (r ≥ 1) 를 씁니다.
func (op *MKOperator) ExtendCGSW(dst, X *CGSW, ups []GadgetBlock, ck *CompressedEvalKey) {
	K := op.checkInput("ExtendCGSW", dst, X, ck)
	if len(ups) < K {
		panic("ExtendCGSW: U_i 가 부족합니다")
	}
	blocks := make([]GadgetBlock, K)
	for i := range blocks {
		blocks[i] = dst.Block(i)
	}
	op.ExtendCLEVA(blocks, X.Block(0), ups)

	buf := op.newKSBuf(K + 1)
	w := NewTensor(op.R, 2)
	last := dst.Block(K)
	for j := range last {
		last[j].Zero()
	}
	for r := 0; r < K; r++ {
		for j := range last {
			c := op.wCol(w, X, ck, r, j) // cLEV_{t_0}(μ t_r) 의 열 j
			op.extendSlotThenAdd(last[j], c[0], c[1], ups[r], r, buf)
		}
	}
}

// DecompressEvalKey 는 Method A 로 Ĝ_h = cGSW_t(t_h) (h = 0..K−1, R_Q, 가젯 g) 를 복원합니다.
func (op *MKOperator) DecompressEvalKey(ck *CompressedEvalKey) *EvalKey {
	ups := op.UpKeys(ck, ck.K)
	evk := NewEvalKey(op.R, ck.K, op.Glen)
	for h := 0; h < ck.K; h++ {
		op.ExtendCGSW(evk.Vals[h], op.InputCGSW(ck, h), ups, ck)
	}
	return evk
}

// ---------------- Method B (Ciphertext-first) ----------------
//
// U_1..U_{K−1} 을 만들지 않고, U_0 으로 첫 블록만 만든 뒤 R_Q 의 암호문 블록 자체에 𝓡^B 을 적용합니다.
//
//	C_0     = Ext_0(L)
//	C_{i+1} = 𝓡^B(C_i) = (Π B_i; A_i) − ModDown_{P_0}(H_Δ^B D_g(A_i))      (RStepB)
//	S C_{i+1} = Π(S C_i) − E_Δ D_g(A_i)/P_0 − (반올림)
//
// 𝓡 은 gadget 분해를 포함하므로 선형이 아닙니다: 𝓡(X + Y) ≠ 𝓡(X) + 𝓡(Y) (분해 결과가 다름).
// 다만 위상에 대해서는 S𝓡(X) = Π(SX) − (작은 오차) 가 X 마다 성립하므로, 아래의 역순 누적에서
// T_i = F_i + 𝓡(T_{i+1}) 의 위상이 귀납적으로 맞습니다 (암호문 자체가 같아지는 것은 아님).
//
// 마지막 블록 (cGSW):
//
//	F_i = Ext_0(W_i)                                       위상 S F_i = μ t_i e_0 gᵀ
//	T_{K−1} = F_{K−1},  T_i = F_i + 𝓡^B(T_{i+1})           위상 S T_i = μ Σ_{r≥i} t_r e_{r−i} gᵀ
//	C_⋆ = T_0                                              위상 S C_⋆ = μ t gᵀ
//
// special modulus 는 P_0 하나만 씁니다 (H_Δ^B, U_0, cGSW_{t_0}(t_r) 모두 R_{QP_0}).

// ExtendCLEVB 는 1차원 cLEV_{t_0}(μ) = L (R_Q) 을 K차원 cLEV_t(μ) = [C_0|…|C_{K−1}] (R_Q) 로 확장합니다 (Method B).
func (op *MKOperator) ExtendCLEVB(dst []GadgetBlock, L GadgetBlock, ck *CompressedEvalKey) {
	buf := op.newKSBuf(len(dst) + 1)
	for j := range dst[0] {
		dst[0][j].Zero()
		op.extendSlotThenAdd(dst[0][j], L[j][0], L[j][1], ck.U0, 0, buf)
	}
	for i := 1; i < len(dst); i++ {
		op.RStepB(dst[i], dst[i-1], ck) // C_i = 𝓡^B(C_{i−1})
	}
}

// ExtendCGSWB 는 1차원 cGSW_{t_0}(μ) = G (R_Q) 를 K차원 cGSW_t(μ) 로 확장해 dst (R_Q) 에 씁니다 (Method B).
func (op *MKOperator) ExtendCGSWB(dst, G *CGSW, ck *CompressedEvalKey) {
	K := op.checkInput("ExtendCGSWB", dst, G, ck)
	glen := op.Glen

	// 앞의 K 개 블록: C_0 = Ext_0(G^{(0)}),  C_i = 𝓡^B(C_{i−1})
	blocks := make([]GadgetBlock, K)
	for i := range blocks {
		blocks[i] = dst.Block(i)
	}
	op.ExtendCLEVB(blocks, G.Block(0), ck)

	// 마지막 블록: 역순 누적 T_i = Ext_0(W_i) + 𝓡^B(T_{i+1})
	buf := op.newKSBuf(K + 1)
	w := NewTensor(op.R, 2)
	addF := func(acc GadgetBlock, i int) { // acc += F_i = Ext_0(W_i)
		for j := range acc {
			c := op.wCol(w, G, ck, i, j)
			op.extendSlotThenAdd(acc[j], c[0], c[1], ck.U0, 0, buf)
		}
	}
	T := NewGadgetBlock(op.R, K+1, glen)
	next := NewGadgetBlock(op.R, K+1, glen)
	addF(T, K-1) // T_{K−1} = F_{K−1}
	for i := K - 2; i >= 0; i-- {
		op.RStepB(next, T, ck) // 𝓡^B(T_{i+1})
		addF(next, i)          // + F_i
		T, next = next, T
	}
	last := dst.Block(K)
	for j := range last {
		last[j].CopyFrom(T[j])
	}
}

// DecompressEvalKeyB 는 Method B 로 Ĝ_h = cGSW_t(t_h) (h = 0..K−1, R_Q, 가젯 g) 를 복원합니다.
func (op *MKOperator) DecompressEvalKeyB(ck *CompressedEvalKey) *EvalKey {
	evk := NewEvalKey(op.R, ck.K, op.Glen)
	for h := 0; h < ck.K; h++ {
		op.ExtendCGSWB(evk.Vals[h], op.InputCGSW(ck, h), ck)
	}
	return evk
}

// ---------------- MGSW 확장: 방법2 (테스트 2) ----------------
//
// 기존 MGSWExtend 는 당사자 i 의 평가키 cGSW_t(t_h) 중 앞 i 개 블록 (= cLEV_t(t_h) 를 i 당사자로 줄인 것) 만 쓰며,
// 매번 D(v)·cLEV_t(t_h) = Σ_{r<z} D(v_r)·C_r^{(h)}  (위상 행 ρ: t_h v_ρ, ρ < z) 를 계산합니다.
// 방법2 는 cLEV_t(t_h) 를 만들지 않고, 같은 값을 작은 키들을 acc 에 차례로 적용해 얻습니다 (모두 R_{QP_0}, 각 곱 후 ÷P_0):
//
//	r = z−1, …, 0 (역순):
//	  w   = ModDown_{P_0}(D(v_r)·cLEV_{t_0}(t_h))          위상 t_h v_r                (1차원)
//	  T  ← 𝓡^B(T) + Ext_0(w)                              (r = z−1 이면 𝓡^B 없이 T = Ext_0(w))
//	        Ext_0(w) = (e_0 w_b; 0) + ModDown_{P_0}(U_0 D(w_a)),  𝓡^B 은 H_Δ^B 와 곱한 뒤 ÷P_0
//	결과: S T = Σ_r t_h v_r e_r  →  행 0..i−1 과 마스크만 남겨 i 당사자로 줄입니다 (Shrink 와 같음).
//
// T 는 K차원 (K+1 행) 에서 계산합니다. 메시지가 놓이는 자리는 최대 z−1 ≤ i−1 ≤ K−1 이라 Π 의 순환이 메시지에 닿지 않습니다.

// evkBBuf 는 방법2 평가키 곱의 작업 버퍼입니다.
type evkBBuf struct {
	decv    [][]ring.Poly // D(v_r): K 개 × Glen, 키스위칭 링 수준 (ModUp)
	T, next Tensor        // K+1 행, R_Q
	w       Tensor        // 2 행, 키스위칭 링
	wq      Tensor        // 2 행, R_Q
	ks, rb  *rBuf
}

// ksRing 은 키스위칭 곱을 하는 링입니다 (P_0 가 있으면 R_{QP_0}, 없으면 R_Q).
func (op *MKOperator) ksRing() *ring.Ring {
	if op.P0Len > 0 {
		return op.RQP0
	}
	return op.R
}

func (op *MKOperator) newEvkBBuf(ck *CompressedEvalKey) *evkBBuf {
	K, rk := ck.K, op.ksRing()
	b := &evkBBuf{decv: make([][]ring.Poly, K), T: NewTensor(op.R, K+1), next: NewTensor(op.R, K+1),
		w: NewTensor(rk, 2), wq: NewTensor(op.R, 2), ks: op.newKSBuf(K + 1), rb: op.newRBufB(ck)}
	for r := range b.decv {
		b.decv[r] = NewTensor(rk, op.Glen)
	}
	return b
}

// hoistedEvkProdB 는 HoistedVectorExtProd(res, decv, 평가키 cGSW_t(t_h) 를 len(decv) 당사자로 줄인 것, zeroidx) 를
// 방법2 키 (ck 의 cLEV_{t_0}(t_h), U_0, H_Δ^B) 로 계산합니다. decv[r] = D_g(v_r) (키스위칭 링으로 ModUp 된 숫자),
// res 는 R_Q, len(decv)+1 행.
func (op *MKOperator) hoistedEvkProdB(res Tensor, decv [][]ring.Poly, ck *CompressedEvalKey, h, zeroidx int, buf *evkBBuf) {
	n, K := len(decv), ck.K
	z := min(n, zeroidx)
	rk := op.ksRing()
	L := ck.CLEV(h) // cLEV_{t_0}(t_h), 2 행
	T, next := buf.T, buf.next
	T.Zero()
	for r := z - 1; r >= 0; r-- {
		if r < z-1 {
			op.rStepB(GadgetBlock{next}, GadgetBlock{T}, ck, buf.rb) // 𝓡^B(T)
			T, next = next, T
		}
		// w = ModDown_{P_0}(D(v_r)·cLEV_{t_0}(t_h))
		buf.w.Zero()
		for j := range L {
			rk.MulCoeffsBarrettThenAdd(decv[r][j], L[j][0], buf.w[0])
			rk.MulCoeffsBarrettThenAdd(decv[r][j], L[j][1], buf.w[1])
		}
		op.Count.GadgetMul++
		if op.P0Len > 0 {
			op.modDownP0(buf.wq, buf.w)
		} else {
			buf.wq.CopyFrom(buf.w)
		}
		op.extendSlotThenAdd(T, buf.wq[0], buf.wq[1], ck.U0, 0, buf.ks) // + Ext_0(w)
	}
	for row := 0; row < n; row++ {
		res[row].Copy(T[row])
	}
	res[n].Copy(T[K])
}

// evkProdB 는 VectorExtProd(res, v, 평가키, zeroidx) 의 방법2 판입니다 (v 를 분해한 뒤 hoistedEvkProdB).
func (op *MKOperator) evkProdB(res, v Tensor, ck *CompressedEvalKey, h, zeroidx int, buf *evkBBuf) {
	n := min(len(v), zeroidx)
	for r := 0; r < n; r++ {
		op.DecomposeTo(buf.decv[r], v[r])
		op.Count.Decomp++
	}
	op.hoistedEvkProdB(res, buf.decv[:len(v)], ck, h, zeroidx, buf)
}

// MGSWExtendB 는 MGSWExtend (= mgsw_extend!) 와 같은 계산을 하되, 평가키 cLEV_t(t_h) 와의 곱을 방법2 로 대신합니다 (신규).
// cks[i−1] 은 당사자 i 의 압축키 (K차원, Shrink 하지 않음). ct 는 idx 로 Shrink 되어 있어야 합니다.
func (op *MKOperator) MGSWExtendB(res *MGSW, ct *CGSW, idx int, cks []*CompressedEvalKey) {
	n, glen := len(cks), op.Glen
	bufs := make([]*evkBBuf, n)
	for i := range bufs {
		bufs[i] = op.newEvkBBuf(cks[i])
	}
	decKS := op.decBuff // 평가키와 곱할 분해 (P_0 가 있으면 QP_0 로 ModUp)
	if op.P0Len > 0 {
		decKS = op.decBuffKS
	}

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
					op.evkProdB(tmp, acctmp, cks[i-1], k-1, z, bufs[i-1])
					op.addTensor(acci, acci, tmp)
				}
			} else {
				decbuff := decKS[:i]
				for k := 1; k <= i; k++ {
					acckprev := res.Basket[k-1].Stack[j-1][:i]
					accknext := res.Basket[k-1].Stack[j-1][:i+1]
					for l := 1; l <= k; l++ {
						op.DecomposeTo(decbuff[l-1], acckprev[l-1])
					}
					op.HoistedVectorExtProd(accknext, decbuff, ct, k)
					op.hoistedEvkProdB(tmp, decbuff, cks[i-1], k-1, k, bufs[i-1])
					op.addTensor(acci, acci, tmp)
				}
				op.VectorExtProd(acci, acci, ct, math.MaxInt)
			}
		}
	}
}

// ---------------- MGSW 확장: 방법1+2 (테스트 2) ----------------
//
// 방법1 의 키 수준 (U_0^H, H_Δ ∈ R_{QP_0P_1}, 곱한 뒤 ÷P_1) 으로 방법2 의 순차 확장을 QP_0 에서 해,
// 원본 평가키와 같은 모양의 cLEV_t(t_h) ∈ R_{QP_0} (가젯 P_0·g) 를 먼저 복원합니다. 이후 MGSW 확장은 기존 MGSWExtend
// 그대로입니다 (D(v) 를 QP_0 로 ModUp → 곱 → ÷P_0).
//
//	입력 L = V_h = cLEV_{t_0}(t_h) = (b; a) ∈ R_{QP_0}            위상 b + a t_0 = P_0 g t_h + e_L
//	C_0 = Ext_0^H(L) = (e_0 b; 0) + ModDown_{P_1}(U_0^H · D_{g'}(a))   (a 를 QP_0 의 소수 d' 개로 분해, QP_0P_1 로 ModUp)
//	      위상 S C_0 = (P_0 g t_h + e_L) e_0 + E_U D_{g'}(a)/P_1 + (반올림)
//	C_i = 𝓡(C_{i−1}) = (Π B; A) − ModDown_{P_1}(H_Δ · D_{g'}(A))      (UpKeyStep)
//	      위상 S C_i = Π(S C_{i−1}) − E_Δ D_{g'}(A)/P_1 − (반올림)
//
// 복원에서 더해지는 항 (E·D/P_1, 반올림) 은 P_0 배 된 메시지 위에 얹히므로, MGSW 확장의 ÷P_0 에서 다시 1/P_0 로 줄어듭니다.
// 그래서 결과 잔차는 원본 평가키를 쓴 것과 거의 같아야 합니다. 키: V_0..V_{K−1} (QP_0), U_0^H, H_Δ (QP_0P_1).
// P_1 이 없으면 U_0^H, H_Δ 도 R_{QP_0} 이고 ModDown_{P_1} 은 생략됩니다.

// ExtendCLEVAB 는 L = cLEV_{t_0}(μ) (R_{QP_0}, 가젯 P_0·g) 을 cLEV_t(μ) = [C_0|…|C_{K−1}] (R_{QP_0}) 로 확장합니다 (방법1+2).
func (op *MKOperator) ExtendCLEVAB(dst []GadgetBlock, L GadgetBlock, ck *CompressedEvalKey) {
	var down func(dst, src Tensor)
	if op.P1Len > 0 {
		down = op.modDownP1
	}
	buf := newRBuf(op.RQP0, op.RFull, op.GlenH, ck.K+1, down != nil)
	for j := range dst[0] {
		dst[0][j].Zero()
		op.extendSlotWith(dst[0][j], L[j][0], L[j][1], ck.U0H, 0, op.RQP0, op.RFull, op.GlenH, down, buf) // C_0 = Ext_0^H(L)
	}
	for i := 1; i < len(dst); i++ {
		op.UpKeyStep(dst[i], dst[i-1], ck.HDelta) // C_i = 𝓡(C_{i−1}), ÷P_1
	}
}

// DecompressCLEVAB 는 방법1+2 로 cLEV_t(t_h) (h = 0..K−1) 를 R_{QP_0} 에서 복원해 평가키 모양 (EvalKey, R_{QP_0}) 으로 돌려줍니다.
// Vals[h] 의 블록 0..K−1 = cLEV_t(t_h) 이고, 블록 K (cGSW 의 마지막 블록) 는 0 입니다.
// MGSWExtend 는 평가키의 앞 블록 (cLEV) 만 쓰므로 (zeroidx ≤ 당사자 수) 그대로 넘길 수 있습니다 (Shrink 도 원본과 같이).
func (op *MKOperator) DecompressCLEVAB(ck *CompressedEvalKey) *EvalKey {
	evk := NewEvalKey(op.RQP0, ck.K, op.Glen)
	blocks := make([]GadgetBlock, ck.K)
	for h := 0; h < ck.K; h++ {
		for i := range blocks {
			blocks[i] = evk.Vals[h].Block(i)
		}
		op.ExtendCLEVAB(blocks, ck.CLEV(h), ck)
	}
	return evk
}

// ---------------- 크기 ----------------

// KeySize 는 압축키 한 구성의 크기입니다. Theory = Σ_원소 N·⌈log2 (그 원소의 모듈러스)⌉ / 8 바이트.
type KeySize struct {
	Polys, Bytes int
	Theory       float64
}

func (op *MKOperator) blocksSize(blocks ...GadgetBlock) KeySize {
	var s KeySize
	for _, b := range blocks {
		for _, col := range b {
			for _, p := range col {
				s.Polys++
				s.Bytes += p.BinarySize()
				s.Theory += float64(op.R.N()) * math.Ceil(log2Big(op.ringAt(p.Level()).ModulusAtLevel[p.Level()])) / 8
			}
		}
	}
	return s
}

// SizeA 는 Method A 가 쓰는 압축키 (U_0, H_Δ, V_1..V_{K−1}, W_0..W_{K−1}) 의 크기입니다.
func (op *MKOperator) SizeA(ck *CompressedEvalKey) KeySize {
	return op.blocksSize(append(append([]GadgetBlock{ck.U0, ck.HDelta}, ck.V[1:]...), ck.W...)...)
}

// SizeB 는 Method B 가 쓰는 압축키 (U_0, H_Δ^B, V_1..V_{K−1}, W_0..W_{K−1}) 의 크기입니다 (P_0 없으면 H_Δ).
func (op *MKOperator) SizeB(ck *CompressedEvalKey) KeySize {
	h := ck.HDeltaB
	if h == nil {
		h = ck.HDelta
	}
	return op.blocksSize(append(append([]GadgetBlock{ck.U0, h}, ck.V[1:]...), ck.W...)...)
}

// SizeMGSWB 는 MGSW 확장 방법2 (MGSWExtendB) 가 쓰는 압축키 (U_0, H_Δ^B, V_1..V_{K−1}) 의 크기입니다 (P_0 없으면 H_Δ).
func (op *MKOperator) SizeMGSWB(ck *CompressedEvalKey) KeySize {
	h := ck.HDeltaB
	if h == nil {
		h = ck.HDelta
	}
	return op.blocksSize(append([]GadgetBlock{ck.U0, h}, ck.V[1:]...)...)
}

// SizeMGSWAB 는 MGSW 확장 방법1+2 (DecompressCLEVAB) 가 쓰는 압축키 (V_0..V_{K−1}, U_0^H, H_Δ) 의 크기입니다.
// V_0 = cLEV_{t_0}(t_0) 은 U_0 의 첫 행과 마지막 행 (2 행) 만 셉니다.
func (op *MKOperator) SizeMGSWAB(ck *CompressedEvalKey) KeySize {
	return op.blocksSize(append([]GadgetBlock{ck.CLEV(0), ck.U0H, ck.HDelta}, ck.V[1:]...)...)
}
