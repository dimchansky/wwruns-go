package wwruns

// Oracle: the exact-method implementation as it was before the streaming integer-count rewrite,
// kept verbatim (only renamed) so tests can require bit-identical Results from the new code.

import (
	"math"
	"math/big"
	"strconv"
	"testing"
)

// oldCombBig computes the binomial coefficient C(n,k) exactly using math/big.
//
// This function returns the exact integer value of n!/(k!(n-k)!) without floating-point
// approximation. Used internally for exact rational arithmetic in the exact method.
//
// Parameters:
//   - n: the total number of items
//   - k: the number of items to choose
//
// Returns:
//   - *big.Int: the exact binomial coefficient "n choose k"
func oldCombBig(n, k int) *big.Int {
	if k < 0 || k > n {
		return big.NewInt(0)
	}
	return new(big.Int).Binomial(int64(n), int64(k))
}

// oldRunsPMFRat computes the exact probability mass function for the runs statistic using rationals.
//
// Returns a map from each possible run count to its exact probability as a *big.Rat,
// using the closed-form counts of Swed & Eisenhart (1943), equation (1).
//
// Parameters:
//   - n1: count of values in the first category (must be ≥1)
//   - n2: count of values in the second category (must be ≥1)
//
// Returns:
//   - map[int]*big.Rat: exact probabilities P(R=r) for each possible run count r
func oldRunsPMFRat(n1, n2 int) map[int]*big.Rat {
	if n1 <= 0 || n2 <= 0 {
		panic("oldRunsPMFRat requires n1,n2 >= 1")
	}
	N := n1 + n2
	total := oldCombBig(N, n1)
	rMin, rMax := runsSupport(n1, n2)
	pmf := make(map[int]*big.Rat, rMax-rMin+1)

	for r := rMin; r <= rMax; r++ {
		var ways *big.Int
		if r%2 == 0 { // r = 2k
			k := r / 2
			ways = new(big.Int).Mul(oldCombBig(n1-1, k-1), oldCombBig(n2-1, k-1))
			ways.Mul(ways, big.NewInt(2))
		} else { // r = 2k + 1
			k := (r - 1) / 2
			term1 := new(big.Int).Mul(oldCombBig(n1-1, k), oldCombBig(n2-1, k-1))
			term2 := new(big.Int).Mul(oldCombBig(n2-1, k), oldCombBig(n1-1, k-1))
			ways = new(big.Int).Add(term1, term2)
		}
		pmf[r] = new(big.Rat).SetFrac(ways, total)
	}
	return pmf
}

// oldCriticalRegionTableStyleRat computes critical values using exact rational arithmetic.
//
// L is the largest r with P(R ≤ r) ≤ α/2 and U the smallest r with P(R ≥ r) ≤ α/2, compared
// exactly in *big.Rat; L = 1 or U = N+2 when no run count is extreme enough. In terms of
// Swed & Eisenhart (1943) Table II, L = u_{α/2} (blank cell → 1) and U = u_{1−α/2} + 1, except
// U = N+2 when u_{1−α/2} is the largest possible run count.
//
// Parameters:
//   - pmf: exact probability mass function (from oldRunsPMFRat)
//   - n1: count of values in the first category
//   - n2: count of values in the second category
//   - alpha: significance level (converted to rational internally)
//
// Returns:
//   - L: lower critical value (reject H0 if R ≤ L)
//   - U: upper critical value (reject H0 if R ≥ U)
func oldCriticalRegionTableStyleRat(pmf map[int]*big.Rat, n1, n2 int, alpha float64) (int, int) {
	N := n1 + n2
	rMin, rMax := runsSupport(n1, n2)

	// Convert alpha to exact decimal rational (p/10^k) to avoid binary rounding
	// This ensures perfect agreement with printed tables for standard alpha values
	alphaStr := strconv.FormatFloat(alpha, 'g', -1, 64)
	alphaRat := new(big.Rat)
	if _, ok := alphaRat.SetString(alphaStr); !ok {
		// Fallback to SetFloat64 if string parsing fails (rare)
		alphaRat.SetFloat64(alpha)
	}
	halfAlpha := new(big.Rat).Quo(alphaRat, big.NewRat(2, 1))

	// Reuse temporary for Add operations to reduce allocations
	tmp := new(big.Rat)

	// Lower critical bound
	tail := new(big.Rat)
	L := 1
	for r := rMin; r <= rMax; r++ {
		p := pmf[r]
		newTail := tmp.Add(tail, p)
		// Check if tail + p <= alpha/2
		if newTail.Cmp(halfAlpha) <= 0 {
			tail.Set(newTail)
			L = r
		} else {
			break
		}
	}

	// Upper critical bound
	tail = new(big.Rat)
	U := N + 2
	for r := rMax; r >= rMin; r-- {
		p := pmf[r]
		newTail := tmp.Add(tail, p)
		if newTail.Cmp(halfAlpha) <= 0 {
			tail.Set(newTail)
			U = r
		} else {
			break
		}
	}

	return L, U
}

// oldComputeExactMethod is the pre-rewrite computeExactMethod.
func oldComputeExactMethod(n1, n2, N, runs int, E, Var, alpha float64, midP bool) Result {
	// Compute the probability mass function using exact rational arithmetic
	pmfRat := oldRunsPMFRat(n1, n2)

	// Compute tail probabilities for the two-sided test using exact rationals:
	// cdfLE = P(R <= observed) - left tail (too few runs)
	// cdfGE = P(R >= observed) - right tail (too many runs)
	// pObs = P(R == observed) - probability of exactly the observed value
	cdfLE := new(big.Rat) // cumulative probability: runs <= observed
	cdfGE := new(big.Rat) // cumulative probability: runs >= observed
	var pObsRat *big.Rat  // point probability at observed value

	// Sum tails in support order (deterministic), not map iteration order
	rMin, rMax := runsSupport(n1, n2)
	for r := rMin; r <= rMax; r++ {
		p := pmfRat[r]
		if r <= runs {
			cdfLE.Add(cdfLE, p)
		}
		if r >= runs {
			cdfGE.Add(cdfGE, p)
		}
		if r == runs {
			pObsRat = p
		}
	}

	// Two-sided p-value: use the smaller tail and double it
	// (This follows the standard approach for discrete two-sided tests)
	var tail *big.Rat
	if cdfLE.Cmp(cdfGE) < 0 {
		tail = new(big.Rat).Set(cdfLE)
	} else {
		tail = new(big.Rat).Set(cdfGE)
	}

	// Optional mid-p adjustment: subtracts half the observed probability
	// for a less conservative (more powerful) test
	if midP && pObsRat != nil {
		halfPObs := new(big.Rat).Quo(pObsRat, big.NewRat(2, 1))
		tail.Sub(tail, halfPObs)
		// Guard against negative due to mid-p when pObs/2 > smaller tail
		if tail.Sign() < 0 {
			tail.SetInt64(0)
		}
	}

	// Final two-sided p-value: double the tail and cap at 1.0
	pTwoRat := new(big.Rat).Mul(tail, big.NewRat(2, 1))
	one := big.NewRat(1, 1)
	if pTwoRat.Cmp(one) > 0 {
		pTwoRat = one
	}

	// Convert to float64 for Result.PValue
	pTwo, _ := pTwoRat.Float64()

	// Get critical bounds using exact rational comparisons
	L, U := oldCriticalRegionTableStyleRat(pmfRat, n1, n2, alpha)

	// Determine direction and rejection by table bounds (Swed & Eisenhart / Mendenhall)
	var why Reason
	reject := false
	if runs <= L {
		why = ReasonTooFew
		reject = true
	} else if runs >= U {
		why = ReasonTooMany
		reject = true
	} else {
		why = ReasonNone
	}

	return Result{
		Method:        MethodExact,
		N1:            n1,
		N2:            n2,
		N:             N,
		Runs:          runs,
		Expected:      E,
		Variance:      Var,
		Z:             math.NaN(), // Result fields adapted to the current struct (no pointers)
		PValue:        pTwo,       // informational; may be mid-p if midP==true
		Alpha:         alpha,
		Reject:        reject,
		Why:           why,
		CriticalLower: L,
		CriticalUpper: U,
	}
}

// sameExact reports whether two exact-method Results are bit-identical in every decision field.
func sameExact(a, b Result) bool {
	return a.PValue == b.PValue && a.CriticalLower == b.CriticalLower && a.CriticalUpper == b.CriticalUpper &&
		a.Reject == b.Reject && a.Why == b.Why
}

// TestExactMatchesOldImplementation requires the streaming integer implementation to return
// bit-identical Results to the previous closed-form big.Rat implementation.
func TestExactMatchesOldImplementation(t *testing.T) {
	t.Parallel()
	check := func(n1, n2, r int, alpha float64, midP bool) {
		t.Helper()
		N := n1 + n2
		E, Var := computeExpectedAndVariance(n1, n2, N)
		got := exactNoErr(n1, n2, N, r, E, Var, alpha, midP, pathInteger)
		want := oldComputeExactMethod(n1, n2, N, r, E, Var, alpha, midP)
		if !sameExact(got, want) {
			t.Errorf("n1=%d n2=%d r=%d alpha=%v midP=%v: got p=%v L=%d U=%d %v %v, old p=%v L=%d U=%d %v %v",
				n1, n2, r, alpha, midP, got.PValue, got.CriticalLower, got.CriticalUpper, got.Reject, got.Why,
				want.PValue, want.CriticalLower, want.CriticalUpper, want.Reject, want.Why)
		}
	}
	// Every attainable R, both mid-p settings, for all n1, n2 ≤ 15; plus α = 0.01 and 0.1 up to 20.
	for n1 := 1; n1 <= 20; n1++ {
		for n2 := 1; n2 <= 20; n2++ {
			rMin, rMax := runsSupport(n1, n2)
			for r := rMin; r <= rMax; r++ {
				if n1 <= 15 && n2 <= 15 {
					check(n1, n2, r, 0.05, false)
					check(n1, n2, r, 0.05, true)
				}
				check(n1, n2, r, 0.01, r%2 == 0)
				check(n1, n2, r, 0.1, r%2 == 1)
			}
		}
	}
	// Bounds for n1, n2 ≤ 40 at several alphas.
	for n1 := 1; n1 <= dpMaxN; n1++ {
		for n2 := 1; n2 <= dpMaxN; n2++ {
			pmf := oldRunsPMFRat(n1, n2)
			for _, alpha := range []float64{0.01, 0.02, 0.05, 0.1, 0.2} {
				wL, wU := oldCriticalRegionTableStyleRat(pmf, n1, n2, alpha)
				if L, U := criticalBounds(n1, n2, alpha); L != wL || U != wU {
					t.Errorf("n1=%d n2=%d alpha=%v: bounds (%d,%d), old (%d,%d)", n1, n2, alpha, L, U, wL, wU)
				}
			}
		}
	}
	// A few large and unbalanced cases at selected R.
	for _, c := range [][2]int{{60, 60}, {1, 500}, {10, 300}, {149, 150}} {
		rMin, rMax := runsSupport(c[0], c[1])
		mid := (rMin + rMax) / 2
		for _, r := range []int{rMin, rMin + 1, mid, rMax - 1, rMax} {
			check(c[0], c[1], r, 0.05, false)
			check(c[0], c[1], r, 0.01, true)
		}
	}
}

// TestRunCountsSumToTotal checks Σ f_r = C(N, n1) for large and unbalanced samples.
func TestRunCountsSumToTotal(t *testing.T) {
	t.Parallel()
	for _, c := range [][2]int{{300, 300}, {1, 500}, {500, 1}, {10, 3000}, {299, 300}, {1, 1}, {2, 1}} {
		sum := new(big.Int)
		forEachRunCount(c[0], c[1], func(_ int, f *big.Int) { sum.Add(sum, f) })
		if want := new(big.Int).Binomial(int64(c[0]+c[1]), int64(c[0])); sum.Cmp(want) != 0 {
			t.Errorf("n1=%d n2=%d: Σf = %s, want C(N,n1) = %s", c[0], c[1], sum, want)
		}
	}
}
