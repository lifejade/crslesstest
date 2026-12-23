package mkfhe

// 평가키 압축 실험 테스트 (신규).
//
//	테스트 1 (TestExtensionNoise): 입력 cLEV/cGSW 를 방법1 (A), 방법2 (B) 키로 확장했을 때 기존 대비 잔차.
//	테스트 2 (TestMGSWExtension): 기존 MGSW 확장을 원본 평가키 / 방법2 키 / 방법1+2 로 했을 때의 MGSW 잔차와 복호.

import (
	"fmt"
	"testing"
)

// maxGrowthBits 는 테스트 1, 2 에서 허용하는 기존 (원본) 대비 잔차 증가 (비트) 입니다.
// Special modulus 로 키 노이즈가 1/P 로 줄어들면, 남는 것은 입력 노이즈와 ModDown 반올림뿐이므로
// 확장 결과는 기존 (직접 암호화) 보다 몇 비트만 커야 합니다.
const maxGrowthBits = 10

// extNoiseSketch 는 테스트 1 의 파라미터입니다 (작은 N 으로 빠르게, P_0, P_1 각 2 소수 ≈ 36비트).
func extNoiseSketch(K int) MKParamSketch {
	return MKParamSketch{MaxParties: K, M: 1 << 13, LogQ: 100, Qlen: 6, LogP: []float64{36, 36}, Plen: []int{2, 2}}
}

// 테스트 1: 모든 블록이 복호 기준 미만이고, σ > 0 이면 기존 대비 증가가 maxGrowthBits 이내여야 합니다.
func TestExtensionNoise(t *testing.T) {
	for _, K := range []int{2, 3, 4} {
		for _, sigma := range []float64{0, 3.2} {
			t.Run(fmt.Sprintf("K%d/sigma=%g", K, sigma), func(t *testing.T) {
				rep, err := ExtensionNoiseTest(extNoiseSketch(K), sigma)
				if rep != nil {
					t.Log("\n" + rep.String())
				}
				if err != nil {
					t.Fatal(err)
				}
				a, b, ok := rep.MaxGrowth()
				if !ok {
					return // σ = 0: 기존 잔차가 0 이라 비교할 것이 없음
				}
				t.Logf("기존 대비 최대 증가: 방법1 %+.2f 비트, 방법2 %+.2f 비트", a, b)
				if a > maxGrowthBits || b > maxGrowthBits {
					t.Fatalf("기존 대비 증가가 %d 비트를 넘음: 방법1 %+.2f, 방법2 %+.2f", maxGrowthBits, a, b)
				}
			})
		}
	}
}

// 테스트 2: 원본, 방법2, 방법1+2 모두 모든 당사자의 MGSW 가 올바르게 복호되고, 방법2 와 방법1+2 의 잔차가
// 원본 대비 maxGrowthBits 이내여야 합니다.
func TestMGSWExtension(t *testing.T) {
	for _, K := range []int{2, 3, 4} {
		for _, sigma := range []float64{0, 3.2} {
			t.Run(fmt.Sprintf("K%d/sigma=%g", K, sigma), func(t *testing.T) {
				rep, err := MGSWExtensionTest(extNoiseSketch(K), sigma)
				if rep != nil {
					t.Log("\n" + rep.String())
				}
				if err != nil {
					t.Fatal(err)
				}
				if b, ab, ok := rep.MaxGrowth(); ok {
					t.Logf("원본 대비 최대 증가: 방법2 %+.2f 비트, 방법1+2 %+.2f 비트", b, ab)
					if b > maxGrowthBits || ab > maxGrowthBits {
						t.Fatalf("원본 대비 증가가 %d 비트를 넘음: 방법2 %+.2f, 방법1+2 %+.2f", maxGrowthBits, b, ab)
					}
				}
			})
		}
	}
}
