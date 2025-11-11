package wwruns

// Independent reference implementations used to validate the library's numbers.
//
// Nothing here calls the closed-form PMF (runsPMFRat) or the library's bound search:
//   - bruteCounts enumerates every arrangement of N ≤ bruteMaxN symbols as a bit mask;
//   - dpCounts counts arrangements with a dynamic program over (trues, falses, last symbol, runs).
//
// The two references are cross-checked against each other, then used as ground truth.

import (
	"math"
	"math/big"
	"math/bits"
	"sync"
)

const (
	bruteMaxN = 20 // 2^20 masks for the largest N; keeps the suite fast
	dpMaxN    = 40 // per-category maximum for the DP reference
)

var (
	bruteOnce sync.Once
	bruteTab  [][][]int64 // bruteTab[N][n1][r] = number of arrangements

	dpOnce sync.Once
	dpTab  [][][]*big.Int // dpTab[n1][n2][r] = number of arrangements
)

// bruteCounts returns, for N = n1+n2 ≤ bruteMaxN, the number of arrangements of n1 trues and
// n2 falses with exactly r runs, indexed by r (0..N).
func bruteCounts(n1, n2 int) []int64 {
	bruteOnce.Do(func() {
		bruteTab = make([][][]int64, bruteMaxN+1)
		for N := 1; N <= bruteMaxN; N++ {
			tab := make([][]int64, N+1)
			for k := range tab {
				tab[k] = make([]int64, N+1)
			}
			low := uint32(1)<<(N-1) - 1 // bits for the N-1 adjacent pairs
			for m := uint32(0); m < 1<<N; m++ {
				ones := bits.OnesCount32(m)
				runs := 1 + bits.OnesCount32((m^(m>>1))&low)
				tab[ones][runs]++
			}
			bruteTab[N] = tab
		}
	})
	return bruteTab[n1+n2][n1]
}

// dpCounts returns, for n1, n2 ≤ dpMaxN, the number of arrangements of n1 trues and n2 falses
// with exactly r runs, indexed by r (0..n1+n2).
func dpCounts(n1, n2 int) []*big.Int {
	dpOnce.Do(func() {
		M := dpMaxN
		R := 2 * M // max runs for a, b ≤ M; every reachable index fits
		// f[last][a][b][r]: sequences with a trues and b falses, ending in `last`, with r runs.
		var f [2][][][]*big.Int
		for last := 0; last < 2; last++ {
			f[last] = make([][][]*big.Int, M+1)
			for a := 0; a <= M; a++ {
				f[last][a] = make([][]*big.Int, M+1)
				for b := 0; b <= M; b++ {
					f[last][a][b] = make([]*big.Int, R+1)
					for r := range f[last][a][b] {
						f[last][a][b][r] = new(big.Int)
					}
				}
			}
		}
		f[1][1][0][1].SetInt64(1) // "T"
		f[0][0][1][1].SetInt64(1) // "F"
		for a := 0; a <= M; a++ {
			for b := 0; b <= M; b++ {
				for r := 1; r <= R; r++ {
					for last := 0; last < 2; last++ {
						c := f[last][a][b][r]
						if c.Sign() == 0 {
							continue
						}
						// append T
						if a < M {
							nr := r
							if last == 0 {
								nr++
							}
							f[1][a+1][b][nr].Add(f[1][a+1][b][nr], c)
						}
						// append F
						if b < M {
							nr := r
							if last == 1 {
								nr++
							}
							f[0][a][b+1][nr].Add(f[0][a][b+1][nr], c)
						}
					}
				}
			}
		}
		dpTab = make([][][]*big.Int, M+1)
		for a := 0; a <= M; a++ {
			dpTab[a] = make([][]*big.Int, M+1)
			for b := 0; b <= M; b++ {
				row := make([]*big.Int, a+b+1)
				for r := range row {
					row[r] = new(big.Int)
					row[r].Add(f[0][a][b][r], f[1][a][b][r])
				}
				dpTab[a][b] = row
			}
		}
	})
	return dpTab[n1][n2]
}

// refPMF returns the exact reference PMF P(R = r), indexed by r (0..n1+n2), from dpCounts.
func refPMF(n1, n2 int) []*big.Rat {
	counts := dpCounts(n1, n2)
	total := new(big.Int)
	for _, c := range counts {
		total.Add(total, c)
	}
	pmf := make([]*big.Rat, len(counts))
	for r, c := range counts {
		pmf[r] = new(big.Rat).SetFrac(c, total)
	}
	return pmf
}

// refDist is a reference PMF with precomputed cumulative tails, indexed by r (0..N).
type refDist struct {
	pmf    []*big.Rat
	le, ge []*big.Rat // P(R ≤ r), P(R ≥ r)
}

// newRefDist returns the reference distribution for (n1, n2), built from dpCounts.
func newRefDist(n1, n2 int) refDist {
	pmf := refPMF(n1, n2)
	n := len(pmf)
	d := refDist{pmf: pmf, le: make([]*big.Rat, n), ge: make([]*big.Rat, n)}
	acc := new(big.Rat)
	for r := 0; r < n; r++ {
		acc.Add(acc, pmf[r])
		d.le[r] = new(big.Rat).Set(acc)
	}
	acc = new(big.Rat)
	for r := n - 1; r >= 0; r-- {
		acc.Add(acc, pmf[r])
		d.ge[r] = new(big.Rat).Set(acc)
	}
	return d
}

// pValue is the two-sided exact p-value (smaller tail doubled, capped at 1), optionally mid-p.
func (d refDist) pValue(r int, midP bool) *big.Rat {
	tail := d.le[r]
	if d.ge[r].Cmp(tail) < 0 {
		tail = d.ge[r]
	}
	tail = new(big.Rat).Set(tail)
	if midP {
		tail.Sub(tail, new(big.Rat).Mul(d.pmf[r], big.NewRat(1, 2)))
		if tail.Sign() < 0 {
			tail.SetInt64(0)
		}
	}
	p := tail.Mul(tail, big.NewRat(2, 1))
	if p.Cmp(big.NewRat(1, 1)) > 0 {
		p.SetInt64(1)
	}
	return p
}

// bounds applies the table definition directly: L is the largest attainable r with
// P(R ≤ r) ≤ α/2 (sentinel 1 if none), U is the smallest attainable r with P(R ≥ r) ≤ α/2
// (sentinel N+2 if none).
func (d refDist) bounds(alpha *big.Rat) (L, U int) {
	N := len(d.pmf) - 1
	half := new(big.Rat).Quo(alpha, big.NewRat(2, 1))
	L, U = 1, N+2
	for r := 0; r <= N; r++ {
		if d.pmf[r].Sign() == 0 {
			continue
		}
		if d.le[r].Cmp(half) <= 0 {
			L = r
		}
		if U == N+2 && d.ge[r].Cmp(half) <= 0 {
			U = r
		}
	}
	return L, U
}

// refMoments returns E[R] and Var[R] of a reference PMF as exact rationals.
func refMoments(pmf []*big.Rat) (E, Var *big.Rat) {
	E, E2 := new(big.Rat), new(big.Rat)
	for r, p := range pmf {
		rr := big.NewRat(int64(r), 1)
		E.Add(E, new(big.Rat).Mul(rr, p))
		E2.Add(E2, new(big.Rat).Mul(new(big.Rat).Mul(rr, rr), p))
	}
	Var = new(big.Rat).Sub(E2, new(big.Rat).Mul(E, E))
	return E, Var
}

// seqWithRuns builds a bool sequence with n1 trues, n2 falses and exactly r runs.
// ok is false when no such sequence exists.
func seqWithRuns(n1, n2, r int) (seq []bool, ok bool) {
	if r < 1 || n1+n2 == 0 {
		return nil, false
	}
	// Choose the starting symbol and the number of blocks per symbol.
	first := true
	bt, bf := (r+1)/2, r/2 // blocks of the first symbol, of the second
	if r%2 == 1 {
		if n1 < bt || n2 < bf {
			first = false
		}
	}
	nFirst, nSecond := n1, n2
	if !first {
		nFirst, nSecond = n2, n1
	}
	if nFirst < bt || nSecond < bf || (bf == 0 && nSecond > 0) || bt == 0 {
		return nil, false
	}
	sizes := func(total, blocks int) []int {
		s := make([]int, blocks)
		for i := range s {
			s[i] = 1
		}
		if blocks > 0 {
			s[0] += total - blocks
		}
		return s
	}
	a, b := sizes(nFirst, bt), sizes(nSecond, bf)
	for i := 0; i < r; i++ {
		v, sz := first, 0
		if i%2 == 0 {
			sz = a[i/2]
		} else {
			v, sz = !first, b[i/2]
		}
		for j := 0; j < sz; j++ {
			seq = append(seq, v)
		}
	}
	return seq, true
}

// relErr returns |got-want|/|want| (or |got| when want is 0).
func relErr(got, want float64) float64 {
	if want == 0 {
		return math.Abs(got)
	}
	return math.Abs(got-want) / math.Abs(want)
}
