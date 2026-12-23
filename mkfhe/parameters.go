// Package mkfhe는 SNUCP/crsless (Multi-key FHE with Non-Interactive Setup in the Plain Model,
// https://eprint.iacr.org/2026/322) 의 Julia 구현을 Lattigo v6 의 ring 패키지 위로 옮긴 것입니다.
//
// 원본 src/parameters.jl 에 대응합니다.
package mkfhe

import (
	"fmt"
	"math"
	"math/big"
)

// MKParamSketch = MKParamSketch(max_parties, CyclotomicParam(M), logQ, Qlen)
type MKParamSketch struct {
	MaxParties int
	M          int     // 원분 차수 (2의 거듭제곱). 링 차수 N = M/2
	LogQ       float64 // Q 전체 비트 수
	Qlen       int     // Q 소수 개수. 0이면 ceil(LogQ/62)
	// Special modulus (신규, 원본에 없음). LogP[l] 은 l 번째 special modulus P_l 의 전체 비트 수.
	// 스위칭키를 다시 스위칭하는 경우를 위해 여러 개 (보통 2 개: P_0, P_1) 를 둘 수 있습니다. nil 이면 P 를 쓰지 않음.
	LogP []float64
	// Plen[l] 은 P_l 의 소수 개수. nil 이거나 길이가 짧거나 값이 0 이면 ceil(LogP[l]/62).
	Plen []int
}

// MKParameters = MKParameters(sketch). dlen 은 원본과 같이 항상 1 (RNS 소수 하나당 가젯 원소 하나).
type MKParameters struct {
	MaxParties int
	M, N       int
	Q          []uint64
	Dlen       int
	P          [][]uint64 // P[l] = special modulus P_l 의 소수 (신규). Q 및 다른 P_l' 의 소수와 겹치지 않음. LogP 가 nil 이면 nil
}

func NewMKParameters(s MKParamSketch) (MKParameters, error) {
	if s.M < 4 || s.M&(s.M-1) != 0 {
		return MKParameters{}, fmt.Errorf("M=%d: Lattigo는 2의 거듭제곱 원분환만 지원합니다", s.M)
	}
	qlen := s.Qlen
	if qlen == 0 {
		qlen = int(math.Ceil(s.LogQ / 62))
	}

	qsize := s.LogQ / float64(qlen)

	q, err := FindPrimePow2(s.M, qsize, qlen)
	if err != nil {
		return MKParameters{}, err
	}

	// Special modulus P_0, P_1, ... (신규): Q 를 먼저 원본과 같이 고른 뒤, 차례로
	// Q 와 앞서 고른 P 의 소수를 피해 만듭니다. 따라서 LogP 를 추가해도 Q 는 바뀌지 않습니다.
	if len(s.Plen) > len(s.LogP) {
		return MKParameters{}, fmt.Errorf("Plen 길이 %d > LogP 길이 %d", len(s.Plen), len(s.LogP))
	}
	var p [][]uint64
	if len(s.LogP) > 0 {
		exclude := make(map[uint64]bool, len(q))
		for _, qi := range q {
			exclude[qi] = true
		}
		p = make([][]uint64, len(s.LogP))
		for l, logP := range s.LogP {
			plen := 0
			if l < len(s.Plen) {
				plen = s.Plen[l]
			}
			if logP <= 0 || plen < 0 {
				return MKParameters{}, fmt.Errorf("P_%d: LogP=%g, Plen=%d (LogP > 0, Plen ≥ 0 이어야 함)", l, logP, plen)
			}
			if plen == 0 {
				plen = int(math.Ceil(logP / 62))
			}
			if p[l], err = findPrimePow2Excluding(s.M, logP/float64(plen), plen, exclude); err != nil {
				return MKParameters{}, fmt.Errorf("special modulus P_%d: %w", l, err)
			}
			for _, pi := range p[l] {
				exclude[pi] = true
			}
		}
	}
	return MKParameters{MaxParties: s.MaxParties, M: s.M, N: s.M / 2, Q: q, Dlen: 1, P: p}, nil
}

// FindPrimePow2 는 HIENAA find_prime_cyclotomic (m이 2의 거듭제곱인 경우)을 그대로 옮긴 것입니다.
// 2^b 근처에서 시작해 p ≡ 1 (mod m) 인 소수를 위로 찾고, 62비트를 넘으면 아래로 찾습니다.
func FindPrimePow2(m int, b float64, n int) ([]uint64, error) {
	return findPrimePow2Excluding(m, b, n, nil)
}

// findPrimePow2Excluding 은 FindPrimePow2 와 같은 순서로 찾되 exclude 에 있는 소수는 건너뜁니다 (P 가 Q 나 다른 P 와 겹치지 않도록).
// exclude 가 nil 이면 FindPrimePow2 와 결과가 같습니다.
func findPrimePow2Excluding(m int, b float64, n int, exclude map[uint64]bool) ([]uint64, error) {
	if b > 62 {
		return nil, fmt.Errorf("62비트보다 큰 소수는 지원하지 않습니다")
	}
	step := uint64(m)
	initial := uint64(math.Floor(math.Pow(2, b)/float64(step)))*step + 1
	current := nextPrime(initial, step)
	if initial == current {
		initial -= step
	}

	primes := make([]uint64, 0, n)
	for math.Log2(float64(current)) < 62 && len(primes) < n {
		if !exclude[current] {
			primes = append(primes, current)
		}
		current = nextPrime(current+step, step)
	}
	if len(primes) < n {
		current = prevPrime(initial, step)
		for len(primes) < n {
			if current <= step {
				return nil, fmt.Errorf("조건을 만족하는 소수가 부족합니다")
			}
			if !exclude[current] {
				primes = append(primes, current)
			}
			current = prevPrime(current-step, step)
		}
	}
	return primes, nil
}

func isPrime(x uint64) bool { return new(big.Int).SetUint64(x).ProbablyPrime(30) }

func nextPrime(x, step uint64) uint64 {
	for !isPrime(x) {
		x += step
	}
	return x
}

func prevPrime(x, step uint64) uint64 {
	for x > step && !isPrime(x) {
		x -= step
	}
	return x
}
