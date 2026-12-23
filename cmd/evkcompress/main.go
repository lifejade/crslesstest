// 평가키 압축 실험 (신규).
//
//	테스트 1: 입력 cLEV_{t0}(μ), cGSW_{t0}(μ) 를 방법1 (A), 방법2 (B) 키로 확장했을 때 기존 (직접 암호화) 대비 잔차.
//	테스트 2: 기존 MGSW 확장 (MGSWExtend) 을 원본 평가키 / 방법2 키 / 방법1+2 (QP0 에서 복원한 cLEV_t) 로 했을 때의
//	         MGSW 잔차와 복호.
//
// -test 의 프리셋을 기본으로 두고 -K, -d (= Qlen, 가젯 길이), -logq, -logn, -logp, -plen 으로 덮어씁니다.
//
//	go run ./cmd/evkcompress                         # 프리셋 2 (K=2), P_0 = P_1 = 60비트
//	go run ./cmd/evkcompress -test 4 -logp 60,60
//	go run ./cmd/evkcompress -K 3 -d 8 -logq 214 -logn 13 -sigma 3.2
//	go run ./cmd/evkcompress -logp ""                # special modulus 없음
//	go run ./cmd/evkcompress -t 2                    # 테스트 2 만
package main

import (
	"flag"
	"fmt"
	"os"
	"strconv"
	"strings"

	"github.com/yourname/crsless-go/mkfhe"
)

func main() {
	testID := flag.Int("test", 2, "기본 프리셋 (2, 4, 8)")
	K := flag.Int("K", 0, "당사자 수 (0 이면 프리셋 값)")
	d := flag.Int("d", 0, "가젯 길이 d = RNS 소수 개수 Qlen (0 이면 프리셋 값)")
	logQ := flag.Float64("logq", 0, "Q 전체 비트 수 목표 (0 이면 프리셋 값)")
	logN := flag.Int("logn", 0, "링 차수 log2 N (0 이면 프리셋 값)")
	sigmas := flag.String("sigma", "0,3.2", "쉼표로 구분한 오차 표준편차 목록 (0 = 오차 없음)")
	logPs := flag.String("logp", "60,60", "special modulus 비트 수 \"P_0,P_1\" (빈 값이면 P 없음)")
	plens := flag.String("plen", "", "special modulus 소수 개수 \"n_0,n_1\" (빈 값이면 ceil(logP/62))")
	tests := flag.String("t", "1,2", "실행할 테스트 번호 목록")
	flag.Parse()

	sketch, ok := mkfhe.RecommendedSketch[*testID]
	if !ok {
		fail("프리셋 -test %d 없음", *testID)
	}
	if *K > 0 {
		sketch.MaxParties = *K
	}
	if *d > 0 {
		sketch.Qlen = *d
	}
	if *logQ > 0 {
		sketch.LogQ = *logQ
	}
	if *logN > 0 {
		sketch.M = 2 << *logN
	}
	for _, f := range splitList(*logPs) {
		v, err := strconv.ParseFloat(f, 64)
		if err != nil {
			fail("-logp 값 %q 를 읽을 수 없음", f)
		}
		sketch.LogP = append(sketch.LogP, v)
	}
	for _, f := range splitList(*plens) {
		v, err := strconv.Atoi(f)
		if err != nil {
			fail("-plen 값 %q 를 읽을 수 없음", f)
		}
		sketch.Plen = append(sketch.Plen, v)
	}

	for _, f := range splitList(*sigmas) {
		sigma, err := strconv.ParseFloat(f, 64)
		if err != nil {
			fail("-sigma 값 %q 를 읽을 수 없음", f)
		}
		for _, tn := range splitList(*tests) {
			switch tn {
			case "1":
				rep, err := mkfhe.ExtensionNoiseTest(sketch, sigma)
				if rep != nil {
					fmt.Println(rep.String())
					if a, b, ok := rep.MaxGrowth(); ok {
						fmt.Printf("  기존 대비 최대 증가: 방법1 %+.2f 비트, 방법2 %+.2f 비트\n\n", a, b)
					}
				}
				if err != nil {
					fail("%v", err)
				}
			case "2":
				rep, err := mkfhe.MGSWExtensionTest(sketch, sigma)
				if rep != nil {
					fmt.Println(rep.String())
					if b, ab, ok := rep.MaxGrowth(); ok {
						fmt.Printf("  원본 대비 최대 증가: 방법2 %+.2f 비트, 방법1+2 %+.2f 비트\n\n", b, ab)
					}
				}
				if err != nil {
					fail("%v", err)
				}
			default:
				fail("-t 값 %q: 테스트는 1, 2 만 있습니다", tn)
			}
		}
	}
	fmt.Println("ALL PASSED")
}

func splitList(s string) []string {
	var out []string
	for _, f := range strings.Split(s, ",") {
		if f = strings.TrimSpace(f); f != "" {
			out = append(out, f)
		}
	}
	return out
}

func fail(format string, args ...any) {
	fmt.Printf(format+"\n", args...)
	os.Exit(1)
}
