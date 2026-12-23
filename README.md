# crsless-go

[SNUCP/crsless](https://github.com/SNUCP/crsless) (Multi-key FHE with Non-Interactive Setup in the Plain Model,
https://eprint.iacr.org/2026/322) 의 Julia 구현을 Go + [Lattigo v6.2.0](https://github.com/tuneinsight/lattigo) 의
`ring` 패키지 위로 옮긴 것입니다. HIENAA 대신 Lattigo 의 RNS 다항식·NTT·샘플러를 씁니다.

## 실행 (Go 1.24 이상)

```
go mod tidy
go run ./cmd/crsless -test 2              # main.jl (K=2)
go run ./cmd/crsless -test 4 -distinct    # K=4, 내부곱을 서로 다른 당사자끼리
go run ./cmd/paramfinder                  # paramfinder.jl
go test ./...                             # K=2 테스트 4개
```

## 파일 대응

| 원본 (Julia) | Go |
|---|---|
| `src/parameters.jl` | `mkfhe/parameters.go` (`MKParamSketch`, `MKParameters`, `FindPrimePow2`) |
| `src/entity.jl` | `mkfhe/entity.go` (`Tensor`, `CGSW`, `EvalKey`, `MLEV`, `MGSW`, `Shrink`) |
| `src/key.jl` | `mkfhe/key.go` (`CGSWKey`, `TernaryCGSWKey`) |
| `src/operator.jl` | `mkfhe/operator.go` (`MKOperator`, `DecomposeTo`, `VectorExtProd`, `HoistedVectorExtProd`, `MGSWExtend`, `HoistedExternalProduct`, `InternalProduct`) |
| `src/encryptor.jl` | `mkfhe/encryptor.go` (`MKEncryptor`, `SalweSampleTo`, `Phase`, `CGSWEncrypt*`, `EvkEncrypt`, `JointDecryptor`) |
| `main.jl` | `mkfhe/tests.go` + `cmd/crsless/main.go` |
| `paramfinder.jl` | `cmd/paramfinder/main.go` |
| HIENAA `Decomposer(Q, 1)` | `MKOperator.Gvec` + `DecomposeTo` (RNS 성분별 중심 표현 확장) |
| HIENAA `SimpleScaler` | `mkfhe/scale.go` (big.Int 로 단순 구현, 검증용) |

## 원본과 다른 점

- 모든 다항식을 항상 NTT 형식으로 보관합니다 (원본은 `isntt` 플래그로 형식을 추적). 분해할 때만 INTT 합니다.
- 당사자 번호 `idx` 는 원본처럼 1부터 시작합니다 (`MGSWExtend(res, ct, idx, evks)`).
- 원본 `rgsw_internal_product_test` 는 `while idx1 != idx2` 때문에 항상 같은 당사자끼리 곱합니다.
  기본값은 원본 동작을 따르고, `-distinct` 를 주면 서로 다른 당사자끼리 곱합니다.
- 소수 선택은 HIENAA `find_prime` 과 같은 알고리즘이라 같은 Q 가 나옵니다 (K=2: 114689, 147457, 163841, 188417, 270337, 286721).

## 메모리

평가키가 당사자당 K 개의 cGSW 이고 각 cGSW 가 glen·(K+1)² 개 다항식이라, K 가 커지면 메모리가 급격히 늘어납니다
(원본도 같은 구조). 대략 K=4 는 1GB 미만, K=8 은 10GB 이상이 필요합니다.

## 평가키 압축 (신규, 원본에 없음)

기존 KeyGen 이 만든 평가키 `G_h = cGSW_t(t_h)` (당사자당 K(K+1)²d 환 원소) 에서
`ek_comp = (U_0, H_Δ, V_1..V_{K-1})` ((K+1)(d+d')+2(K−1)d 환 원소) 를 만듭니다. H_⋆ 를 뺐기 때문에 서버 복원 (`DecompressEvalKey`) 은 현재 비활성입니다.

**Special modulus (CKKS hybrid 키스위칭 방식)**: `MKParamSketch.LogP = []float64{P_0, P_1}` 로 켭니다 (없으면 기존과 동일).
일반 암호문 (cGSW, MGSW) 은 Q 에 두고, 평가키 G_h 와 U_0, V_h 는 QP_0 에서 가젯 P_0·g 로 만듭니다.
평가키와의 외부곱 (`MGSWExtend` 안의 키스위칭) 은 Q 숫자를 QP_0 로 ModUp → 곱 → P_0 로 ModDown 합니다.
H_Δ 는 QP_0P_1 에서 QP_0 가젯 (d' = len(Q)+len(P_0) 열) 에 P_1 을 곱해 새로 암호화하고,
`UpKeyStep` 에서 P_1 로 ModDown 하여 Up key 노이즈를 줄입니다.

**복원 (cGSW_{t_0}(t_h) → cGSW_t(t_h))**: Method A (`DecompressEvalKey`, Key-first: U_i = 𝓡^i(U_0) 를 만든 뒤 C_i = Ext_i)
와 Method B (`DecompressEvalKeyB`, Ciphertext-first: C_0 = Ext_0, C_{i+1} = 𝓡(C_i), 마지막 블록은 역순 누적 T_i = F_i + 𝓡(T_{i+1}))
를 모두 제공합니다. 입력 cGSW_{t_0}(t_h) 와 출력 Ĝ_h 는 R_Q (가젯 g) 이고, QP_0 키와의 곱은 모두 ModUp → 곱 → P_0 ModDown 입니다.
Method A 는 P_0, P_1 을 모두 씁니다 (U_i 생성은 H_Δ ∈ QP_0P_1 로 P_1 ModDown, 확장 Ext_i 는 U_i ∈ QP_0 로 P_0 ModDown).
Method B 는 P_0 만 씁니다 (𝓡 은 Q 암호문에 H_Δ^B ∈ QP_0, 가젯 P_0·g 로 적용하고 P_0 ModDown). 둘 다 H_⋆ 를 쓰지 않습니다. 실험: `go run ./cmd/evkcompress -test 4 -logp 60,60`.

**MGSW 확장 방법1+2** (`DecompressCLEVAB`): cLEV_{t_0}(t_h) ∈ QP_0 를 QP_0 에 둔 채 방법2 의 순차 확장
(C_0 = Ext_0 (U_0^H), C_{i+1} = 𝓡(C_i) (H_Δ)) 으로 cLEV_t(t_h) ∈ QP_0 (가젯 P_0·g) 를 복원합니다.
U_0^H (cGSW_t(t_0) 블록 0) 와 H_Δ 는 QP_0P_1, 가젯 P_1·g' 이고 곱한 뒤 P_1 로 ModDown 합니다.
복원 결과는 원본 평가키의 앞 K 블록과 같은 모양이라 기존 `MGSWExtend` 가 그대로 씁니다 (P_0 ModDown).
복원에서 생긴 오차는 P_0 배 된 메시지 위에 얹히므로 MGSW 확장의 ÷P_0 에서 사라지고, 잔차는 원본과 같습니다.
기존 코드는 수정하지 않았습니다. 이번 단계는 통신량 압축의 프로토타입이며 (full 키 생성 후 압축), 클라이언트 KeyGen 비용은 줄이지 않습니다.

| 파일 | 내용 |
|---|---|
| `mkfhe/compress.go` | `CompressEvalKey`, `UpKeyStep` (= R), `UpKeys`, `ExtendCLEVA/B`, `DecompressEvalKey(B)`, `MGSWExtendB`, `ExtendCLEVAB`, `DecompressCLEVAB`, 직렬화 |
| `mkfhe/compress_check.go` | 잔차 측정, σ=0 암호화기, 테스트 1 `ExtensionNoiseTest` (입력 cLEV/cGSW 를 방법1/방법2 로 확장 → 기존 직접 암호화 대비 잔차), 테스트 2 `MGSWExtensionTest` (기존 MGSW 확장: 원본 평가키 vs 방법2 키 `MGSWExtendB` vs 방법1+2 `DecompressCLEVAB` → `MGSWExtend`; 사용자 ct 도 QP_0) |
| `mkfhe/compress_test.go` | `TestExtensionNoise`, `TestMGSWExtension` (K=2,3,4 × σ=0,3.2, 기존/원본 대비 +10비트 이내, MGSW 복호) |
| `cmd/evkcompress` | 테스트 1, 2 실행: `go run ./cmd/evkcompress -test 4` (기본 -logp 60,60, `-logp ""` 이면 P 없음, `-t 2` 이면 테스트 2 만) |

잔차 판정 기준은 가젯 자리 복호 정확성 조건 `|e| < Q/(2·max q_j)` 입니다. 정확성 검증일 뿐 보안 증명이 아닙니다.

**알려진 한계**: 복원 키 Ĝ_h 의 블록 1..K−1 은 가젯 곱이 두 번 (R 단계의 `H_Δ D_g(A)`, Extension 의 `U_i D_g(a)`) 쌓여
노이즈가 신선한 키보다 훨씬 큽니다 (K=2: 2^4 → 2^51, K=4: 2^4 → 2^103). 기존 파라미터 (dlen=1, 자릿수 ≈ q_i/2) 에서
MGSWExtend 는 통과하지만 (여유 K=2 약 7비트, K=4 약 5비트) 그 위의 InternalProduct 는 노이즈 예산을 넘어 복호에 실패합니다.
σ=0 에서는 InternalProduct 까지 정확하므로 대수적 구성은 맞고, 해결하려면 더 작은 가젯 자릿수 또는 더 큰 Q 가 필요합니다.
