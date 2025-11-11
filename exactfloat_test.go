package wwruns

import (
	"fmt"
	"math"
	"math/big"
	"math/rand/v2"
	"testing"
)

// floatAlphas are the significance levels used for the floating-point path, as decimal rationals.
var floatAlphas = []struct {
	f float64
	r *big.Rat
}{
	{0.01, big.NewRat(1, 100)},
	{0.05, big.NewRat(1, 20)},
	{0.10, big.NewRat(1, 10)},
	{1e-10, big.NewRat(1, 10_000_000_000)},
	{0.999999, big.NewRat(999_999, 1_000_000)},
	{1e-150, new(big.Rat).SetFrac(big.NewInt(1), new(big.Int).Exp(big.NewInt(10), big.NewInt(150), nil))},
}

// pClose reports whether a floating-point p-value matches the reference within the documented accuracy:
// relative error ≤ rel for normal-range values, absolute error ≤ 1e-300 below that.
func pClose(got, w, rel float64) bool {
	if math.Abs(got-w) <= 1e-300 {
		return true
	}
	return math.Abs(got-w) <= rel*w
}

// TestExactFloatMatchesReference runs the floating-point path against the independent DP reference
// for every n1, n2 ≤ 40: bounds must be identical whenever the path is confident, and the p-value
// must agree to 1e-12.
func TestExactFloatMatchesReference(t *testing.T) {
	t.Parallel()
	declined := 0
	for n1 := 1; n1 <= dpMaxN; n1++ {
		for n2 := 1; n2 <= dpMaxN; n2++ {
			d := newRefDist(n1, n2)
			rMin, rMax := runsSupport(n1, n2)
			for _, a := range floatAlphas {
				st, ok := exactTailsFloat(n1, n2, rMin, a.f)
				if !ok {
					declined++
					continue
				}
				if wL, wU := d.bounds(a.r); st.L != wL || st.U != wU {
					t.Fatalf("(%d,%d) α=%g: float bounds (%d,%d), reference (%d,%d)", n1, n2, a.f, st.L, st.U, wL, wU)
				}
			}
			N := n1 + n2
			E, Var := computeExpectedAndVariance(n1, n2, N)
			wL, wU := d.bounds(big.NewRat(1, 20))
			for r := rMin; r <= rMax; r++ {
				if n1 > 25 && n2 > 25 && n1 != n2 {
					break // every r for n1, n2 ≤ 25 and for equal counts; bounds above cover the rest
				}
				for _, midP := range []bool{false, n1 <= 20 && n2 <= 20} {
					got := exactNoErr(n1, n2, N, r, E, Var, 0.05, midP, pathFloat)
					if want, _ := d.pValue(r, midP).Float64(); !pClose(got.PValue, want, 1e-12) {
						t.Fatalf("(%d,%d) r=%d midP=%v: float p %.17g, reference %.17g", n1, n2, r, midP, got.PValue, want)
					}
					if got.CriticalLower != wL || got.CriticalUpper != wU {
						t.Fatalf("(%d,%d) r=%d: bounds (%d,%d), reference (%d,%d)", n1, n2, r, got.CriticalLower, got.CriticalUpper, wL, wU)
					}
				}
			}
		}
	}
	// Declines happen only at exact ties with α/2 and must stay rare.
	if declined > 20 {
		t.Errorf("float path declined %d (n1, n2, α) cases, want only exact ties", declined)
	}
}

// intCumulative returns S(r) = #arrangements with R ≤ r for every r in [0, rMax], and C(N, n1), from
// one integer pass.
func intCumulative(n1, n2 int) (S []*big.Int, total *big.Int) {
	_, rMax := runsSupport(n1, n2)
	S = make([]*big.Int, rMax+1)
	acc := new(big.Int)
	for r := range S {
		S[r] = new(big.Int)
	}
	forEachRunCount(n1, n2, func(r int, f *big.Int) {
		acc.Add(acc, f)
		S[r].Set(acc)
	})
	for r := 1; r <= rMax; r++ { // r = 0, 1 are empty; fill gaps (none inside the support)
		if S[r].Sign() == 0 {
			S[r].Set(S[r-1])
		}
	}
	return S, new(big.Int).Binomial(int64(n1+n2), int64(n1))
}

// intReference derives the exact tails, p-value and bounds from the integer cumulative counts, using
// integer comparisons (no big.Rat normalisation, which is slow at these sizes).
type intReference struct {
	S     []*big.Int // S[r] = #arrangements with R ≤ r
	total *big.Int
	rMin  int
}

// geCount returns #arrangements with R ≥ r.
func (ref intReference) geCount(r int) *big.Int {
	if r <= 0 {
		return new(big.Int).Set(ref.total)
	}
	return new(big.Int).Sub(ref.total, ref.S[r-1])
}

// prob returns count/total as a float64 (correctly rounded to well below 1e-15 relative).
func (ref intReference) prob(count *big.Int) float64 {
	q := new(big.Float).SetPrec(256).Quo(new(big.Float).SetPrec(256).SetInt(count), new(big.Float).SetPrec(256).SetInt(ref.total))
	f, _ := q.Float64()
	return f
}

// p is the two-sided p-value: the smaller tail doubled, capped at 1.
func (ref intReference) p(r int) float64 {
	tail := ref.S[r]
	if g := ref.geCount(r); g.Cmp(tail) < 0 {
		tail = g
	}
	return math.Min(1, 2*ref.prob(tail))
}

// bounds returns L and U at alpha (U < 0 means the sentinel N+2): 2·count·den ≤ num·total.
func (ref intReference) bounds(alpha *big.Rat) (L, U int) {
	limit := new(big.Int).Mul(alpha.Num(), ref.total)
	ok := func(count *big.Int) bool {
		x := new(big.Int).Mul(count, alpha.Denom())
		return x.Lsh(x, 1).Cmp(limit) <= 0
	}
	L, U = 1, -1
	for r := ref.rMin; r < len(ref.S); r++ {
		if ok(ref.S[r]) {
			L = r
		} else {
			break
		}
	}
	for r := len(ref.S) - 1; r >= ref.rMin; r-- {
		if ok(ref.geCount(r)) {
			U = r
		} else {
			break
		}
	}
	return L, U
}

// TestExactFloatLargeSamples compares the floating-point path with the integer computation at sizes
// where the default uses it, including rare kinds in long series, at run counts across the support.
func TestExactFloatLargeSamples(t *testing.T) {
	t.Parallel()
	sizes := [][2]int{{2001, 20_000}, {2500, 2500}, {100, 99_900}, {3000, 60_000}, {2001, 10_000_000}, {1, 50_000}}
	for _, c := range sizes {
		t.Run(fmt.Sprintf("%d_%d", c[0], c[1]), func(t *testing.T) {
			t.Parallel()
			n1, n2 := c[0], c[1]
			N := n1 + n2
			S, total := intCumulative(n1, n2)
			rMin, rMax := runsSupport(n1, n2)
			ref := intReference{S: S, total: total, rMin: rMin}
			E, Var := computeExpectedAndVariance(n1, n2, N)
			sd := math.Sqrt(Var)
			rs := []int{rMin, rMax}
			for _, k := range []float64{-10, -5, -3, -2, -1, -0.5, 0, 0.5, 1, 2, 3, 5, 10} {
				r := int(math.Round(E + k*sd))
				rs = append(rs, max(rMin, min(r, rMax)))
			}
			if n1 == 2001 && n2 == 10_000_000 {
				rs = append(rs, 3999, 3997) // the example from the README: exact p ≈ 0.123 and ≈ 0.016
			}
			for _, a := range floatAlphas[:4] {
				wL, wU := ref.bounds(a.r)
				if wU < 0 {
					wU = N + 2
				}
				for _, r := range rs {
					st, ok := exactTailsFloat(n1, n2, r, a.f)
					if !ok {
						t.Errorf("r=%d α=%g: float path declined", r, a.f)
						continue
					}
					if st.L != wL || st.U != wU {
						t.Errorf("r=%d α=%g: bounds (%d,%d), integer (%d,%d)", r, a.f, st.L, st.U, wL, wU)
					}
					got := exactNoErr(n1, n2, N, r, E, Var, a.f, false, pathFloat)
					if want := ref.p(r); !pClose(got.PValue, want, 1e-13) {
						t.Errorf("r=%d α=%g: p %.12g, integer %.12g", r, a.f, got.PValue, want)
					}
				}
			}
			if n1 == 2001 && n2 == 10_000_000 {
				got := exactNoErr(n1, n2, N, 3999, E, Var, 0.05, false, pathAuto)
				if got.Reject || math.Abs(got.PValue-0.123) > 0.001 {
					t.Errorf("(2001, 10⁷) R=3999: p=%v reject=%v, want p ≈ 0.123, no reject", got.PValue, got.Reject)
				}
			}
		})
	}
}

// TestExactFloatRandomSizes is a seeded property test in the floating-point regime.
func TestExactFloatRandomSizes(t *testing.T) {
	t.Parallel()
	rng := rand.New(rand.NewPCG(7, 11))
	for range 5 {
		n1 := 2001 + rng.IntN(1000)
		n2 := 10_000 + rng.IntN(90_000)
		S, total := intCumulative(n1, n2)
		rMin, rMax := runsSupport(n1, n2)
		ref := intReference{S: S, total: total, rMin: rMin}
		E, Var := computeExpectedAndVariance(n1, n2, n1+n2)
		wL, wU := ref.bounds(big.NewRat(1, 20))
		if wU < 0 {
			wU = n1 + n2 + 2
		}
		for range 10 {
			r := int(math.Round(E + (rng.Float64()*8-4)*math.Sqrt(Var)))
			r = max(rMin, min(r, rMax))
			got := exactNoErr(n1, n2, n1+n2, r, E, Var, 0.05, false, pathAuto)
			if got.CriticalLower != wL || got.CriticalUpper != wU || !pClose(got.PValue, ref.p(r), 1e-13) {
				t.Errorf("(%d,%d) r=%d: p=%v bounds (%d,%d), integer p=%v bounds (%d,%d)", n1, n2, r, got.PValue,
					got.CriticalLower, got.CriticalUpper, ref.p(r), wL, wU)
			}
		}
	}
}

// TestExactFloatGuard sets α/2 exactly equal to a decisive tail (an exact tie, built as a rational) so
// the error guard must trip: at L and L+1, at U and U−1, and at both support edges; slightly off the
// tie the double-double path must be confident and agree with the integers. End to end, the exact tie
// (3,14) at α = 0.05 must fall back and match the integer path.
func TestExactFloatGuard(t *testing.T) {
	t.Parallel()
	for _, c := range [][2]int{{2500, 2500}, {2001, 20_000}, {40, 7}} {
		n1, n2 := c[0], c[1]
		S, total := intCumulative(n1, n2)
		rMin, rMax := runsSupport(n1, n2)
		ref := intReference{S: S, total: total, rMin: rMin}
		L, U := ref.bounds(big.NewRat(1, 20))
		frac := func(x *big.Int) *big.Rat { return new(big.Rat).SetFrac(x, total) }
		ties := map[string]*big.Rat{
			"P(R≤L)":    frac(S[L]),
			"P(R≤L+1)":  frac(S[L+1]),
			"P(R≥U)":    frac(ref.geCount(U)),
			"P(R≥U−1)":  frac(ref.geCount(U - 1)),
			"P(R≤rMin)": frac(S[rMin]),
			"P(R≥rMax)": frac(ref.geCount(rMax)),
		}
		for name, half := range ties {
			if f, _ := half.Float64(); half.Cmp(big.NewRat(1, 2)) >= 0 || f < floatMinAlpha {
				continue // not a valid α/2 for the float path (tiny α always takes the integers)
			}
			if _, ok := exactTailsHalf(n1, n2, rMin, half); ok {
				t.Errorf("(%d,%d) α/2 = %s: guard did not trip", n1, n2, name)
			}
			// 1e-15 relative off the tie: confident, and the bounds match the integers.
			for _, f := range []*big.Rat{big.NewRat(1_000_000_000_000_001, 1_000_000_000_000_000), big.NewRat(999_999_999_999_999, 1_000_000_000_000_000)} {
				off := new(big.Rat).Mul(half, f)
				st, ok := exactTailsHalf(n1, n2, rMin, off)
				wL, wU := ref.bounds(new(big.Rat).Mul(off, big.NewRat(2, 1)))
				if wU < 0 {
					wU = n1 + n2 + 2
				}
				if !ok || st.L != wL || st.U != wU {
					t.Errorf("(%d,%d) α/2 = %s·%s: ok=%v bounds (%d,%d), integer (%d,%d)", n1, n2, name, f.FloatString(15), ok, st.L, st.U, wL, wU)
				}
			}
		}
	}
	// End to end: (3,14) has an exact tie at α = 0.05, so the float path must defer to the integers.
	N := 17
	E, Var := computeExpectedAndVariance(3, 14, N)
	if _, ok := exactTailsFloat(3, 14, 2, 0.05); ok {
		t.Error("(3,14) α = 0.05: exact tie not detected")
	}
	rMin, rMax := runsSupport(3, 14)
	for r := rMin; r <= rMax; r++ {
		got := exactNoErr(3, 14, N, r, E, Var, 0.05, false, pathFloat)
		want := exactNoErr(3, 14, N, r, E, Var, 0.05, false, pathInteger)
		if !sameExact(got, want) {
			t.Errorf("(3,14) r=%d: %+v, integer %+v", r, got, want)
		}
	}
}

// TestExactFloatDifferential compares the default floating-point path with the integer path on
// random sizes and on adversarial α: exactly twice a tail probability, one ulp away, ±1e-11 relative,
// and the edges 1e-200 and 1−1e-16. Whenever the float path is confident its bounds, decision and
// p-value must match; otherwise it must fall back and match exactly.
func TestExactFloatDifferential(t *testing.T) {
	t.Parallel()
	rng := rand.New(rand.NewPCG(3, 5))
	for range 40 {
		n1, n2 := 1+rng.IntN(300), 1+rng.IntN(300)
		N := n1 + n2
		S, total := intCumulative(n1, n2)
		rMin, rMax := runsSupport(n1, n2)
		ref := intReference{S: S, total: total, rMin: rMin}
		E, Var := computeExpectedAndVariance(n1, n2, N)
		rt := rMin + rng.IntN(rMax-rMin+1)
		tie := 2 * ref.prob(S[rt])
		alphas := []float64{
			0.05, 1e-200, 1 - 1e-16, tie, math.Nextafter(tie, 0), math.Nextafter(tie, 2),
			tie * (1 + 1e-11), tie * (1 - 1e-11),
		}
		for _, alpha := range alphas {
			if !validAlpha(alpha) {
				continue
			}
			for range 3 {
				r := rMin + rng.IntN(rMax-rMin+1)
				for _, midP := range []bool{false, true} {
					got := exactNoErr(n1, n2, N, r, E, Var, alpha, midP, pathFloat)
					want := exactNoErr(n1, n2, N, r, E, Var, alpha, midP, pathInteger)
					if got.CriticalLower != want.CriticalLower || got.CriticalUpper != want.CriticalUpper ||
						got.Reject != want.Reject || got.Why != want.Why || !pClose(got.PValue, want.PValue, 1e-13) {
						t.Fatalf("(%d,%d) r=%d α=%v midP=%v: float %+v, integer %+v", n1, n2, r, alpha, midP, got, want)
					}
				}
			}
		}
	}
}
