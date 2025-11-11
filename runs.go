package wwruns

import (
	"errors"
	"fmt"
	"math"
	"math/big"
	"strconv"
	"strings"
)

// Option configures Test: the significance level, the method and its details. Options are
// applied in order; nil options are skipped, and the first invalid option makes Test return its
// error (later options are ignored).
type Option func(*config)

// config holds the internal configuration state for a runs test.
// It is populated by applying Option functions before the test is executed.
type config struct {
	alpha  float64
	midP   bool
	method Method // MethodUnknown (the zero value) selects automatically
	noCC   bool   // disable continuity correction in the normal approximation
	err    error
}

// WithAlpha sets the two-sided significance level α (default 0.05).
//
// For the normal method H0 is rejected when PValue ≤ α. For the exact method the decision
// uses the critical bounds, each tail at α/2, computed exactly with α taken as its shortest
// decimal (0.05 is exactly 1/20); without mid-p this agrees with PValue ≤ α up to float64
// rounding of PValue.
//
// alpha must be finite and strictly between 0 and 1; other values make Test return an error.
func WithAlpha(alpha float64) Option {
	return func(cfg *config) {
		if cfg.err != nil {
			return
		}
		if !validAlpha(alpha) {
			cfg.err = fmt.Errorf("wwruns: alpha must be in (0, 1), got %v", alpha)
			return
		}
		cfg.alpha = alpha
	}
}

// WithContinuityCorrection toggles the continuity correction of the normal approximation.
//
// With the correction (the default), the statistic is
// Z = sign(R−E)·max(|R−E|−0.5, 0)/σ, which tracks the exact distribution more closely.
// Without it, Z = (R−E)/σ, the statistic used in the NIST/SEMATECH e-Handbook
// (section 1.3.5.13). The option has no effect on the exact method, which is the default up to
// σ = √Var[R] = 10⁵; to reproduce a NIST or textbook z value, also pass WithMethod(MethodNormal).
func WithContinuityCorrection(on bool) Option {
	return func(cfg *config) {
		if cfg.err != nil {
			return
		}
		cfg.noCC = !on
	}
}

// WithMidP toggles the mid-p adjustment of the reported exact p-value.
//
// With mid-p, half the probability of the observed run count is subtracted from the smaller
// tail before doubling, which makes the reported p-value less conservative. It changes only
// Result.PValue: Reject, Why and the critical bounds are unaffected, so PValue ≤ Alpha with
// Reject == false is possible. It applies whenever the exact method runs (including when
// forced) and has no effect on the normal method.
func WithMidP(mid bool) Option {
	return func(cfg *config) {
		if cfg.err != nil {
			return
		}
		cfg.midP = mid
	}
}

// WithMethod selects the computation method instead of the automatic choice.
//
// By default, Test uses the exact method (see the package documentation). MethodNormal gives the
// normal approximation, for example to reproduce a textbook z value; MethodExact forces the exact
// integer computation, giving bit-exact p-values but taking seconds for large balanced samples.
//
// With MethodNormal, Test returns an error if the sample sizes don't meet the
// requirements (both n1>10 and n2>10, and positive variance). With MethodExact, it returns an
// error if the integer computation would exceed the cost budget (a second or two; for balanced
// samples beyond roughly 20 000 + 20 000 values).
//
// Only MethodExact and MethodNormal can be selected; any other value makes Test return an error.
// MethodDegenerate only occurs when one kind of value is absent.
func WithMethod(m Method) Option {
	return func(cfg *config) {
		if cfg.err != nil {
			return
		}
		switch m {
		case MethodExact, MethodNormal:
			cfg.method = m
		default:
			cfg.err = fmt.Errorf("wwruns: WithMethod accepts only MethodExact or MethodNormal, got %v", m)
		}
	}
}

// Method identifies which computation approach was used in the runs test.
type Method int

const (
	// MethodUnknown is the zero value: no method was selected or run (for example a zero Result).
	MethodUnknown Method = iota

	// MethodExact indicates exact combinatorial computation via probability mass function.
	// This is the default whenever both kinds of value are present and σ = √Var[R] ≤ 10⁵.
	MethodExact

	// MethodNormal indicates the normal approximation (continuity-corrected by default,
	// see WithContinuityCorrection). It is the default only for σ = √Var[R] > 10⁵, where it agrees with
	// the exact p-value to about 1/σ; it can be forced whenever n1 > 10 and n2 > 10.
	MethodNormal

	// MethodDegenerate indicates a degenerate case where only one category is present.
	// The runs test is not applicable in this situation.
	MethodDegenerate
)

// String returns a human-readable name for the Method.
func (m Method) String() string {
	switch m {
	case MethodUnknown:
		return "unknown"
	case MethodExact:
		return "exact"
	case MethodNormal:
		return "normal"
	case MethodDegenerate:
		return "degenerate"
	default:
		return fmt.Sprintf("Method(%d)", int(m))
	}
}

// Reason indicates the direction of deviation when the null hypothesis is rejected.
type Reason int

const (
	// ReasonNone means H0 was not rejected. Why is never ReasonNone when Reject is true.
	ReasonNone Reason = iota

	// ReasonTooFew indicates rejection due to too few runs: the two kinds of value cluster.
	ReasonTooFew

	// ReasonTooMany indicates rejection due to too many runs: the two kinds of value alternate.
	ReasonTooMany
)

// String returns a human-readable description of the Reason.
func (r Reason) String() string {
	switch r {
	case ReasonNone:
		return ""
	case ReasonTooFew:
		return "too few"
	case ReasonTooMany:
		return "too many"
	default:
		return fmt.Sprintf("Reason(%d)", int(r))
	}
}

// Result carries the outcome of the runs test.
//
// H0: every ordering of these N1 and N2 values is equally likely. Ha: some orderings are more likely
// (too few or too many runs).
type Result struct {
	Method Method // MethodExact, MethodNormal or MethodDegenerate
	N1     int    // count of true values in the input
	N2     int    // count of false values in the input
	N      int    // N1 + N2
	Runs   int    // observed number of runs R (1 for degenerate input)

	// Expected is E[R] = 1 + 2·N1·N2/N and Variance is
	// Var[R] = 2·N1·N2·(2·N1·N2 − N)/(N²·(N−1)); both NaN for MethodDegenerate.
	Expected float64
	Variance float64

	// Z is the test statistic for MethodNormal and NaN otherwise, including the default exact method;
	// select MethodNormal with WithMethod if you need a z value. ContinuityCorrection reports
	// whether Z was continuity-corrected (always false for the other methods).
	Z                    float64
	ContinuityCorrection bool

	// MidP reports whether PValue is the mid-p value (exact method with WithMidP(true)).
	MidP bool

	// PValue is the two-sided p-value. In plain words: imagine shuffling these same values into a
	// random order many times; PValue is about twice the share of shuffles whose run count is at
	// least as far out as the observed one in the same direction (capped at 1). A small PValue means
	// the observed order would be unusual for a shuffle; it is NOT the probability that the data are
	// random. H0 is rejected when PValue ≤ Alpha (exact method: see CriticalLower/CriticalUpper).
	//
	// Precisely: for the exact method the smaller tail doubled and capped at 1 (mid-p if
	// requested), for the normal method 2·(1−Φ(|Z|)) (an approximation), and 1 for
	// MethodDegenerate. It is a float64; it is 0 only when the true value is below the smallest
	// float64 (about 1e-308).
	PValue float64

	Alpha  float64 // significance level used for the decision
	Reject bool    // whether H0 is rejected at Alpha (never for MethodDegenerate)
	Why    Reason  // ReasonTooFew or ReasonTooMany when Reject is true, ReasonNone otherwise

	// CriticalLower (L) and CriticalUpper (U) are the exact method's critical bounds, 0 for the
	// other methods (0 is never a run count): H0 is rejected when R ≤ L or R ≥ U. L is the largest
	// r with P(R ≤ r) ≤ α/2 and U the smallest r with P(R ≥ r) ≤ α/2. If even the most extreme run
	// count has tail probability above α/2, the bound is set to 1 or N+2, outside the possible run
	// counts, so that tail never rejects; for very small samples (e.g. N1 = N2 = 4 at α = 0.05) both
	// are sentinels and the test cannot reject at all.
	CriticalLower int
	CriticalUpper int
}

// Summary returns a multi-line, human-readable explanation of the test result.
func (r Result) Summary() string {
	var b strings.Builder
	fmt.Fprintln(&b, "Wald–Wolfowitz Runs Test (two-sided)")
	if r.Method == MethodUnknown {
		fmt.Fprintln(&b, "No test was run (zero Result).")
		return b.String()
	}
	fmt.Fprintln(&b, "In plain words:", r.Interpretation())
	fmt.Fprintln(&b)
	fmt.Fprintln(&b, "H0: every ordering of these n1 and n2 values is equally likely")
	fmt.Fprintln(&b, "Ha: some orderings are more likely (too few or too many runs)")
	fmt.Fprintln(&b)
	fmt.Fprintf(&b, "Counts: n1 = %d, n2 = %d, N = %d\n", r.N1, r.N2, r.N)
	fmt.Fprintf(&b, "Observed runs: R = %d\n", r.Runs)
	if !math.IsNaN(r.Expected) {
		fmt.Fprintf(&b, "Expected E[R] = %.4f\n", r.Expected)
	}
	if !math.IsNaN(r.Variance) {
		fmt.Fprintf(&b, "Variance Var[R] = %.6f\n", r.Variance)
	}
	fmt.Fprintln(&b)

	switch r.Method {
	case MethodNormal:
		if r.ContinuityCorrection {
			fmt.Fprintln(&b, "Method: normal approximation, with continuity correction")
		} else {
			fmt.Fprintln(&b, "Method: normal approximation, without continuity correction (as in NIST e-Handbook 1.3.5.13)")
		}
		if !math.IsNaN(r.Z) {
			fmt.Fprintf(&b, "Test statistic: Z = %.4f\n", r.Z)
		}
		fmt.Fprintf(&b, "Significance level: α = %g\n", r.Alpha)
		if validAlpha(r.Alpha) {
			fmt.Fprintf(&b, "Critical value (two-sided): z_(1-α/2) = %.4f\n", zCrit(r.Alpha))
		} else {
			fmt.Fprintln(&b, "Critical value (two-sided): n/a (invalid α)")
		}
		fmt.Fprintln(&b, "Decision rule: Reject H0 if |Z| ≥ z_(1-α/2)")
		fmt.Fprintf(&b, "p-value (two-sided): %.6g\n", r.PValue)
		if r.Reject {
			why := r.Why.String()
			if why != "" {
				fmt.Fprintf(&b, "Decision: Reject H0 at α = %g (%s runs).\n", r.Alpha, why)
			} else {
				fmt.Fprintf(&b, "Decision: Reject H0 at α = %g.\n", r.Alpha)
			}
		} else {
			fmt.Fprintf(&b, "Decision: Fail to reject H0 at α = %g.\n", r.Alpha)
		}
	case MethodExact:
		fmt.Fprintln(&b, "Method: exact via combinatorics")
		fmt.Fprintf(&b, "Significance level: α = %g\n", r.Alpha)
		if r.CriticalLower != 0 && r.CriticalUpper != 0 {
			fmt.Fprintf(&b, "Critical region (two-sided): Reject H0 if R ≤ %d or R ≥ %d\n", r.CriticalLower, r.CriticalUpper)
			if r.CriticalLower == 1 || r.CriticalUpper == r.N+2 {
				fmt.Fprintln(&b, "(A bound of 1 or N+2 lies outside the possible run counts: that tail can never reject.)")
			}
		}
		if r.MidP {
			fmt.Fprintf(&b, "p-value (two-sided, mid-p; informational): %.6g\n", r.PValue)
		} else {
			fmt.Fprintf(&b, "p-value (two-sided): %.6g\n", r.PValue)
		}
		if r.Reject {
			why := r.Why.String()
			if why != "" {
				fmt.Fprintf(&b, "Decision: Reject H0 at α = %g (%s runs).\n", r.Alpha, why)
			} else {
				fmt.Fprintf(&b, "Decision: Reject H0 at α = %g.\n", r.Alpha)
			}
		} else {
			fmt.Fprintf(&b, "Decision: Fail to reject H0 at α = %g.\n", r.Alpha)
		}
	case MethodDegenerate:
		fmt.Fprintln(&b, "Method: degenerate — only one category present; test not applicable")
		fmt.Fprintln(&b, "Decision: cannot perform runs test (no variation).")
	}
	return b.String()
}

// String implements fmt.Stringer with a one-line summary suitable for logs, for example
// "exact: N1=8 N2=22 runs=7 p=0.0158 α=0.05: reject (too few runs)". Use Summary for the full report.
func (r Result) String() string {
	var decision string
	switch {
	case r.Method == MethodUnknown:
		return "unknown: no test was run"
	case r.Method == MethodDegenerate:
		decision = "not applicable (one kind of value)"
	case r.Reject && r.Why == ReasonNone:
		decision = "reject"
	case r.Reject:
		decision = "reject (" + r.Why.String() + " runs)"
	default:
		decision = "fail to reject"
	}
	return fmt.Sprintf("%v: N1=%d N2=%d runs=%d p=%.3g α=%g: %s", r.Method, r.N1, r.N2, r.Runs, r.PValue, r.Alpha, decision)
}

// Counts are the sufficient statistics of the runs test: the number of values of each kind and the
// number of runs (maximal stretches of equal values). Build them with Counter, CountLabels,
// CountAboveBelow or CountAboveBelowMedian, or fill them in directly (for example from SQL).
type Counts struct {
	N1   int // values of the first kind (true)
	N2   int // values of the second kind (false)
	Runs int // maximal stretches of equal values
}

// Errors that callers may want to tell apart; Test wraps them with details, so match them with
// errors.Is.
var (
	// ErrInvalidCounts means the Counts cannot come from a real sequence (negative or empty counts,
	// N above 2^53, or a run count outside the possible range).
	ErrInvalidCounts = errors.New("wwruns: invalid counts")

	// ErrTooExpensive means the requested exact computation would exceed the cost budget (a second
	// or two): WithMethod(MethodExact) on a large sample, or, at large sizes, α below 1e-200 or
	// within about 1e-22 of a tail probability. Retrying with WithMethod(MethodNormal), or with the
	// default method or a different α, avoids it.
	ErrTooExpensive = errors.New("wwruns: computation too expensive")
)

// maxN is the largest supported N = N1 + N2: up to 2^53 every count converts to float64 exactly.
const maxN = 1 << 53

// validate reports whether c can come from a real sequence.
func (c Counts) validate() error {
	switch {
	case c.N1 < 0 || c.N2 < 0:
		return fmt.Errorf("%w: N1 and N2 must not be negative (got %d, %d)", ErrInvalidCounts, c.N1, c.N2)
	case c.N1 > maxN-c.N2:
		return fmt.Errorf("%w: N1 + N2 must be at most 2^53 (got %d + %d)", ErrInvalidCounts, c.N1, c.N2)
	case c.N1+c.N2 == 0:
		return fmt.Errorf("%w: empty input (N1 = N2 = 0)", ErrInvalidCounts)
	case c.N1 == 0 || c.N2 == 0:
		if c.Runs != 1 {
			return fmt.Errorf("%w: with only one kind of value Runs must be 1 (got %d)", ErrInvalidCounts, c.Runs)
		}
	default:
		if rMin, rMax := runsSupport(c.N1, c.N2); c.Runs < rMin || c.Runs > rMax {
			return fmt.Errorf("%w: Runs must be between %d and %d for N1 = %d, N2 = %d (got %d)",
				ErrInvalidCounts, rMin, rMax, c.N1, c.N2, c.Runs)
		}
	}
	return nil
}

// Test performs the two-sided Wald–Wolfowitz runs test on the counts c. The behaviour is tuned via
// functional options:
//   - WithAlpha (default 0.05) sets the significance level used for Reject.
//   - WithMidP enables the mid-p adjustment for the exact method (default false).
//   - WithMethod chooses the normal or exact method explicitly (normal demands n1>10 && n2>10).
//   - WithContinuityCorrection toggles the normal approximation's continuity correction (default true).
//
// It returns an error wrapping ErrInvalidCounts for counts that cannot come from a sequence; an error
// wrapping ErrTooExpensive when an exact computation would exceed the cost budget (WithMethod(MethodExact)
// on a large sample, or, at sizes where integers are expensive, an α below 1e-200 or, essentially never,
// within about 1e-22 of a tail probability); and a plain error for an invalid option or a selected
// normal method that cannot be applied (small or one-kind sample).
func Test(c Counts, opts ...Option) (Result, error) {
	cfg := config{alpha: 0.05}
	for _, opt := range opts {
		if opt != nil {
			opt(&cfg)
		}
	}
	if cfg.err != nil {
		return Result{}, cfg.err
	}
	if err := c.validate(); err != nil {
		return Result{}, err
	}
	n1, n2, runs := c.N1, c.N2, c.Runs
	N := n1 + n2

	// Degenerate: need both categories present
	if n1 == 0 || n2 == 0 {
		if cfg.method == MethodNormal {
			return Result{}, errors.New("wwruns: the normal method needs both kinds of value present; only one kind was found")
		}
		return makeDegenerateResult(n1, n2, N, cfg.alpha), nil
	}

	E, Var := computeExpectedAndVariance(n1, n2, N)

	useNormal, err := selectMethod(n1, n2, Var, cfg)
	if err != nil {
		return Result{}, err
	}
	if useNormal {
		return computeNormalApproximation(n1, n2, N, runs, E, Var, cfg.alpha, !cfg.noCC), nil
	}
	if cfg.method == MethodExact { // selected exact: integers
		if intCost(n1, n2) > intCostBudget {
			return Result{}, fmt.Errorf("%w: the exact integer computation for N1 = %d, N2 = %d would take far too long; use the default method", ErrTooExpensive, n1, n2)
		}
		return computeExactMethod(n1, n2, N, runs, E, Var, cfg.alpha, cfg.midP, pathInteger)
	}
	if math.Sqrt(Var) > sigmaMax {
		return computeNormalApproximation(n1, n2, N, runs, E, Var, cfg.alpha, !cfg.noCC), nil
	}
	return computeExactMethod(n1, n2, N, runs, E, Var, cfg.alpha, cfg.midP, pathAuto)
}

// ---------------- Internal helpers (counting, combinatorics, math) ----------------

// makeDegenerateResult creates a Result for degenerate cases where only one category is present.
//
// Parameters:
//   - n1: count of true values in the sequence
//   - n2: count of false values in the sequence
//   - N: total length of the sequence (n1 + n2)
//   - alpha: significance level for hypothesis testing
func makeDegenerateResult(n1, n2, N int, alpha float64) Result {
	return Result{
		Method:   MethodDegenerate,
		N1:       n1,
		N2:       n2,
		N:        N,
		Runs:     ifThenInt(N > 0, 1, 0),
		Expected: math.NaN(),
		Variance: math.NaN(),
		Z:        math.NaN(),
		PValue:   1.0,
		Alpha:    alpha,
		Reject:   false,
		Why:      ReasonNone,
	}
}

// computeExpectedAndVariance calculates the expected value and variance of the runs statistic.
//
// Parameters:
//   - n1: count of true values in the sequence
//   - n2: count of false values in the sequence
//   - N: total length of the sequence (n1 + n2)
//
// Returns:
//   - E: expected value E[R] = 1 + 2*n1*n2/N
//   - Var: variance Var[R] = 2*n1*n2*(2*n1*n2 - N)/(N^2*(N-1))
func computeExpectedAndVariance(n1, n2, N int) (E, Var float64) {
	E = 1.0 + (2.0*float64(n1)*float64(n2))/float64(N)
	Var = 0.0
	if N > 1 {
		Var = (2.0 * float64(n1) * float64(n2) * (2.0*float64(n1)*float64(n2) - float64(N))) / (float64(N) * float64(N) * float64(N-1))
	}
	return E, Var
}

// Integer-path limits of the default exact method: integers when N ≤ exactIntMaxN or the smaller
// count is ≤ exactIntMaxMin, floating point (exactTailsFloat, with integer fallback) otherwise. The
// integer cost grows roughly as m²·log(N/m) with m the smaller count, so these keep it within tens of
// milliseconds (≈ 34 ms at 5000/5000, ≈ 33 ms at 2000/9 998 000).
const (
	exactIntMaxN   = 10_000
	exactIntMaxMin = 2000
)

// sigmaMax is the largest σ = √Var[R] for which the default evaluates the exact distribution (in
// double-double, about 1 s at the limit on a laptop); beyond it the default is the normal
// approximation, whose p-value agrees with the exact one to about 1e-5 relative or better there for
// moderate |Z| (both counts then exceed ~2·10¹⁰; see the package documentation).
const sigmaMax = 1e5

// intCostBudget bounds the integer computation, estimated by intCost (≈ 1–2.5 ns per unit on a laptop,
// so a second or two at the budget).
const intCostBudget = 6e8

// intCost estimates the work of the integer exact computation, m²·log2(N/m + 1) with m the smaller
// count, in float64 so that it cannot overflow.
func intCost(n1, n2 int) float64 {
	m := float64(min(n1, n2))
	return m * m * math.Log2(float64(n1+n2)/m+1)
}

// exactPath selects how computeExactMethod evaluates the exact distribution.
type exactPath int

const (
	pathAuto    exactPath = iota // integers within the limits above, floating point beyond
	pathInteger                  // always integers (WithMethod(MethodExact))
	pathFloat                    // floating point whenever exactTailsFloat is confident (tests)
)

// selectMethod determines whether to use the normal approximation (only when forced) or the exact
// method.
//
// Parameters:
//   - n1: count of true values in the sequence
//   - n2: count of false values in the sequence
//   - Var: variance of the runs statistic Var[R]
//   - cfg: configuration containing the selected method and other settings
//
// Returns:
//   - useNormal: true if normal approximation should be used, false for exact method
//   - err: error if forced normal method cannot be applied (requires n1>10, n2>10, Var>0)
func selectMethod(n1, n2 int, Var float64, cfg config) (useNormal bool, err error) {
	if cfg.method == MethodNormal {
		if !(n1 > 10 && n2 > 10 && Var > 0) {
			return false, fmt.Errorf("wwruns: the normal method needs more than 10 values of each kind (have n1=%d, n2=%d); use the default or MethodExact", n1, n2)
		}
	}

	if cfg.method != MethodUnknown {
		useNormal = cfg.method == MethodNormal
	}
	return useNormal, nil
}

// computeNormalApproximation performs the runs test using the normal approximation,
// continuity-corrected when cc is true (uncorrected matches the NIST e-Handbook).
//
// Parameters:
//   - n1: count of true values in the sequence
//   - n2: count of false values in the sequence
//   - N: total length of the sequence (n1 + n2)
//   - runs: observed number of runs in the sequence
//   - E: expected value of the runs statistic E[R]
//   - Var: variance of the runs statistic Var[R]
//   - alpha: significance level for hypothesis testing
//   - cc: whether to apply the continuity correction
//
// With cc the deviation |R−E| is shrunk by 0.5 but never past zero, so Z keeps the sign
// of R−E and is exactly 0 (p = 1) when |R−E| ≤ 0.5.
func computeNormalApproximation(n1, n2, N, runs int, E, Var, alpha float64, cc bool) Result {
	sigma := math.Sqrt(Var)
	diff := float64(runs) - E
	dev := math.Abs(diff)
	if cc {
		dev = math.Max(dev-0.5, 0)
	}
	var zSigned float64
	why := ReasonNone
	if dev > 0 {
		zSigned = math.Copysign(dev/sigma, diff)
		if diff > 0 {
			why = ReasonTooMany
		} else {
			why = ReasonTooFew
		}
	}
	zAbs := math.Abs(zSigned)
	// erfc keeps full relative precision in the tail; 2·(1−Φ(|Z|)) would round to 0 beyond |Z| ≈ 8.3.
	pTwo := math.Erfc(zAbs / math.Sqrt2)
	reject := pTwo <= alpha
	return Result{
		Method:               MethodNormal,
		N1:                   n1,
		N2:                   n2,
		N:                    N,
		Runs:                 runs,
		Expected:             E,
		Variance:             Var,
		Z:                    zSigned,
		ContinuityCorrection: cc,
		PValue:               clamp01(pTwo),
		Alpha:                alpha,
		Reject:               reject,
		Why:                  ifThenReason(reject, why, ReasonNone),
	}
}

// computeExactMethod performs the runs test using exact combinatorial computation.
//
// It is the default. With path pathAuto it uses integers within the limits exactIntMaxN /
// exactIntMaxMin and exactTailsFloat beyond (falling back to integers when that is not confident);
// pathInteger always uses integers. On the integer path exactTails streams the run counts once, in
// integers over the common denominator C(N, n1), giving the tail counts at the observed R and the
// critical bounds; the two-sided p-value is twice the smaller tail (minus P(R = observed) for mid-p),
// capped at 1, and is converted to float64 only at the end.
//
// Decision policy:
// The rejection decision is based on critical bounds: reject H0 if R ≤ L or R ≥ U.
// The two-sided p-value is computed and reported in the Result, but the formal decision
// uses the table-style critical region. This matches classical statistical tables.
//
// Parameters:
//   - n1: count of true values in the sequence
//   - n2: count of false values in the sequence
//   - N: total length of the sequence (n1 + n2)
//   - runs: observed number of runs in the sequence
//   - E: expected value of the runs statistic E[R]
//   - Var: variance of the runs statistic Var[R]
//   - alpha: significance level for hypothesis testing
//   - midP: whether to apply the mid-p adjustment to the tail probability
//
// Returns:
//   - Result with Method=MethodExact, containing p-value, critical bounds (L, U),
//     rejection decision, and direction of deviation (Why)
func computeExactMethod(n1, n2, N, runs int, E, Var, alpha float64, midP bool, path exactPath) (Result, error) {
	useFloat := path == pathFloat ||
		(path == pathAuto && N > exactIntMaxN && min(n1, n2) > exactIntMaxMin)
	if useFloat {
		if st, ok := exactTailsFloat(n1, n2, runs, alpha); ok {
			// 2·min(tail), or tail + strictly-beyond tail for mid-p, capped at 1.
			tail, beyond := st.le, st.ltStrict
			if st.tailLeGe > 0 {
				tail, beyond = st.ge, st.gtStrict
			}
			p := 2 * tail
			if midP {
				p = tail + beyond
			}
			return exactResult(n1, n2, N, runs, E, Var, alpha, midP, math.Min(p, 1), st.L, st.U), nil
		}
		if path == pathAuto && intCost(n1, n2) > intCostBudget {
			if !(alpha >= floatMinAlpha) {
				return Result{}, fmt.Errorf("%w: α = %v is below %v, which at this sample size needs an exact integer computation that is too large; use a larger α or WithMethod(MethodNormal)", ErrTooExpensive, alpha, floatMinAlpha)
			}
			return Result{}, fmt.Errorf("%w: α = %v equals a tail probability of the runs distribution to within about 1e-22, so the decision would need an exact integer computation that is too large; use a slightly different α", ErrTooExpensive, alpha)
		}
	}
	st := exactTails(n1, n2, runs, alpha)

	// Two-sided p-value as an exact fraction of total: 2·min(tail) (minus P(R=runs) for mid-p),
	// clamped to [0, total], converted to float64 once.
	tail := st.le
	if st.ge.Cmp(tail) < 0 {
		tail = st.ge
	}
	num := new(big.Int).Lsh(tail, 1)
	if midP {
		num.Sub(num, st.obs) // never negative: both tails include the observed count
	}
	if num.Cmp(st.total) > 0 {
		num.Set(st.total)
	}
	pTwo, _ := new(big.Rat).SetFrac(num, st.total).Float64()
	return exactResult(n1, n2, N, runs, E, Var, alpha, midP, pTwo, st.L, st.U), nil
}

// exactResult builds the exact-method Result; the decision comes only from the bounds L and U.
func exactResult(n1, n2, N, runs int, E, Var, alpha float64, midP bool, pTwo float64, L, U int) Result {
	var why Reason
	reject := false
	if runs <= L {
		why = ReasonTooFew
		reject = true
	} else if runs >= U {
		why = ReasonTooMany
		reject = true
	}

	return Result{
		Method:        MethodExact,
		N1:            n1,
		N2:            n2,
		N:             N,
		Runs:          runs,
		Expected:      E,
		Variance:      Var,
		Z:             math.NaN(),
		PValue:        pTwo, // informational; mid-p if midP
		MidP:          midP,
		Alpha:         alpha,
		Reject:        reject,
		Why:           why,
		CriticalLower: L,
		CriticalUpper: U,
	}
}

// runsSupport returns the theoretical minimum and maximum number of runs possible.
//
// For a sequence with n1 values of one type and n2 values of another:
//   - Minimum runs (rMin) is 2 (all values of one type, then all of the other)
//   - Maximum runs (rMax) is 2*min(n1,n2) when n1==n2, or 2*min(n1,n2)+1 when n1≠n2
//
// Parameters:
//   - n1: count of values in the first category
//   - n2: count of values in the second category
//
// Returns:
//   - rMin: theoretical minimum number of runs
//   - rMax: theoretical maximum number of runs
func runsSupport(n1, n2 int) (int, int) {
	if n1 == 0 || n2 == 0 {
		return 1, 1
	}
	rMin := 2
	rMax := 2 * min(n1, n2)
	if n1 != n2 {
		rMax++
	}
	return rMin, rMax
}

// zCrit computes the critical value for a two-sided normal test at significance level alpha.
//
// Returns the value z such that P(|Z| > z) = alpha for a standard normal Z, equivalently
// z = Φ^(-1)(1 - alpha/2), where Φ^(-1) is the inverse of the standard normal CDF.
// This is used to determine rejection regions for the normal approximation method.
//
// Parameters:
//   - alpha: significance level (e.g., 0.05 for a 5% two-sided test)
//
// Returns:
//   - z_(1-alpha/2): the critical value from the standard normal distribution
func zCrit(alpha float64) float64 { return normPPF(1 - alpha/2) }

// normPPF computes the inverse of the standard normal cumulative distribution function (quantile function).
//
// Given a probability p, returns the value z such that P(Z ≤ z) = p for a standard normal Z.
// This implementation uses Acklam's rational approximation algorithm, which provides high accuracy
// (relative error less than 1.15e-9) across the entire range.
//
// The function handles edge cases: returns -Inf for p=0, +Inf for p=1, and panics if p is outside [0,1].
//
// Parameters:
//   - p: probability value (must be in the range [0, 1])
//
// Returns:
//   - z: the value such that Φ(z) = p, where Φ is the standard normal CDF
//
// Panics:
//   - if p is not in the range [0, 1] (excluding exact 0 and 1 which return infinities)
func normPPF(p float64) float64 {
	if !(p > 0 && p < 1) {
		if p == 0 {
			return math.Inf(-1)
		}
		if p == 1 {
			return math.Inf(1)
		}
		panic("p must be in (0,1)")
	}
	// Coefficients
	a := []float64{
		-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
		1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00,
	}
	b := []float64{
		-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
		6.680131188771972e+01, -1.328068155288572e+01,
	}
	c := []float64{
		-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
		-2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00,
	}
	d := []float64{
		7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
		3.754408661907416e+00,
	}
	plow := 0.02425
	phigh := 1 - plow
	if p < plow {
		q := math.Sqrt(-2 * math.Log(p))
		return (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q + c[5]) /
			((((d[0]*q+d[1])*q+d[2])*q+d[3])*q + 1)
	}
	if p > phigh {
		q := math.Sqrt(-2 * math.Log(1-p))
		return -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q + c[5]) /
			((((d[0]*q+d[1])*q+d[2])*q+d[3])*q + 1)
	}
	q := p - 0.5
	r := q * q
	num := (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r + a[5]) * q
	den := ((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r + 1
	return num / den
}

// forEachRunCount calls fn(r, f) for every possible run count r in ascending order, where f is the
// number of arrangements of n1 + n2 symbols (n1, n2 ≥ 1) with exactly r runs (Swed & Eisenhart
// 1943, eq. (1)):
//
//	f(2k)   = 2·C(n1−1, k−1)·C(n2−1, k−1)
//	f(2k+1) = C(n1−1, k)·C(n2−1, k−1) + C(n1−1, k−1)·C(n2−1, k)
//
// The binomials are advanced incrementally, C(a, k+1) = C(a, k)·(a−k)/(k+1) (exact division), so the
// pass keeps O(1) big integers alive. f is reused between calls and must not be retained.
func forEachRunCount(n1, n2 int, fn func(r int, f *big.Int)) {
	a, b := int64(n1-1), int64(n2-1)
	// cA = C(a, k−1), nA = C(a, k); likewise for b. Start at k = 1.
	cA, nA := big.NewInt(1), big.NewInt(a)
	cB, nB := big.NewInt(1), big.NewInt(b)
	f, t := new(big.Int), new(big.Int)
	_, rMax := runsSupport(n1, n2)
	for k := int64(1); ; k++ {
		r := int(2 * k)
		if r > rMax {
			return
		}
		f.Mul(cA, cB)
		f.Lsh(f, 1)
		fn(r, f)
		if r+1 > rMax {
			return
		}
		f.Mul(nA, cB)
		t.Mul(cA, nB)
		f.Add(f, t)
		fn(r+1, f)
		// k → k+1: C(x, k+1) = C(x, k)·(x−k)/(k+1); it becomes and stays 0 once k ≥ x.
		cA, nA = nA, advanceBinomial(cA, nA, a, k)
		cB, nB = nB, advanceBinomial(cB, nB, b, k)
	}
}

// advanceBinomial returns C(x, k+1) given cur = C(x, k), reusing the storage of spare.
func advanceBinomial(spare, cur *big.Int, x, k int64) *big.Int {
	if k >= x {
		return spare.SetInt64(0)
	}
	spare.Mul(cur, big.NewInt(x-k))
	return spare.Quo(spare, big.NewInt(k+1))
}

// exactStats holds the exact-method quantities as integer counts over the common denominator total.
type exactStats struct {
	total  *big.Int // C(N, n1): number of arrangements
	le, ge *big.Int // arrangements with R ≤ runs and R ≥ runs (nil if runs < 0)
	obs    *big.Int // arrangements with R = runs (nil if runs < 0)
	L, U   int      // critical bounds, see Result.CriticalLower / CriticalUpper
}

// exactTails computes, in one ascending pass over the run counts with O(1) live big integers, the
// critical bounds at alpha and (when runs ≥ 0) the tail counts at the observed number of runs, which
// must then be a possible run count.
//
// With S(r) the number of arrangements with R ≤ r, α = num/den taken from alpha's shortest decimal
// form (0.05 is exactly 1/20), and total = C(N, n1):
//   - L is the largest r with P(R ≤ r) ≤ α/2, i.e. 2·S(r)·den ≤ num·total (1 if none);
//   - U is the smallest r with P(R ≥ r) ≤ α/2, i.e. 2·(total − S(r−1))·den ≤ num·total (N+2 if none).
//
// Both conditions are monotone in r, so a single pass finds them. These are the table-style bounds
// of Swed & Eisenhart (1943) Table II: L = u_{α/2} (blank cell → 1) and U = u_{1−α/2} + 1, except
// U = N+2 when u_{1−α/2} is the largest possible run count.
func exactTails(n1, n2, runs int, alpha float64) exactStats {
	if n1 <= 0 || n2 <= 0 {
		panic("exactTails requires n1, n2 >= 1")
	}
	N := n1 + n2
	total := new(big.Int).Binomial(int64(N), int64(n1))

	alphaRat, ok := new(big.Rat).SetString(strconv.FormatFloat(alpha, 'g', -1, 64))
	if !ok {
		alphaRat = new(big.Rat).SetFloat64(alpha)
	}
	limit := new(big.Int).Mul(alphaRat.Num(), total) // num·total
	den := alphaRat.Denom()

	st := exactStats{total: total, L: 1, U: N + 2}
	S := new(big.Int)    // S(r)
	prev := new(big.Int) // S(r−1)
	lhs := new(big.Int)
	lowerOpen := true
	forEachRunCount(n1, n2, func(r int, f *big.Int) {
		prev.Set(S)
		S.Add(S, f)
		if lowerOpen {
			lhs.Mul(S, den)
			lhs.Lsh(lhs, 1)
			if lhs.Cmp(limit) <= 0 {
				st.L = r
			} else {
				lowerOpen = false
			}
		}
		if st.U == N+2 {
			lhs.Sub(total, prev)
			lhs.Mul(lhs, den)
			lhs.Lsh(lhs, 1)
			if lhs.Cmp(limit) <= 0 {
				st.U = r
			}
		}
		if r == runs {
			st.le = new(big.Int).Set(S)
			st.ge = new(big.Int).Sub(total, prev)
			st.obs = new(big.Int).Set(f)
		}
	})
	if runs >= 0 && st.le == nil {
		panic("exactTails: runs outside the possible run counts")
	}
	return st
}

// criticalBounds returns the exact method's critical bounds (L, U) at alpha; see exactTails.
func criticalBounds(n1, n2 int, alpha float64) (L, U int) {
	st := exactTails(n1, n2, -1, alpha)
	return st.L, st.U
}

// runsPMFRat returns the exact distribution P(R = r) for every possible run count r, built from the
// same counts as the exact method (forEachRunCount). It materialises all probabilities and is meant
// for tests and small samples.
func runsPMFRat(n1, n2 int) map[int]*big.Rat {
	if n1 <= 0 || n2 <= 0 {
		panic("runsPMFRat requires n1, n2 >= 1")
	}
	total := new(big.Int).Binomial(int64(n1+n2), int64(n1))
	pmf := make(map[int]*big.Rat)
	forEachRunCount(n1, n2, func(r int, f *big.Int) {
		pmf[r] = new(big.Rat).SetFrac(f, total)
	})
	return pmf
}

// validAlpha reports whether alpha is a usable significance level: finite and in (0, 1).
func validAlpha(alpha float64) bool { return alpha > 0 && alpha < 1 }

// clamp01 constrains a float64 value to the range [0, 1].
//
// Values less than 0 are clamped to 0, values greater than 1 are clamped to 1,
// and values already in [0, 1] are returned unchanged. This is used to ensure
// computed probabilities remain valid even with floating-point rounding errors.
//
// Parameters:
//   - x: the value to clamp
//
// Returns:
//   - x clamped to the range [0, 1]
func clamp01(x float64) float64 {
	if x < 0 {
		return 0
	}
	if x > 1 {
		return 1
	}
	return x
}

// ifThenInt returns one of two integer values based on a boolean condition.
//
// This is a simple ternary-like helper to avoid repetitive if-else statements.
//
// Parameters:
//   - cond: the condition to evaluate
//   - a: value to return if cond is true
//   - b: value to return if cond is false
//
// Returns:
//   - a if cond is true, b otherwise
func ifThenInt(cond bool, a, b int) int {
	if cond {
		return a
	}
	return b
}

// ifThenReason returns one of two Reason values based on a boolean condition.
//
// This is a simple ternary-like helper to avoid repetitive if-else statements when
// selecting between Reason values.
//
// Parameters:
//   - cond: the condition to evaluate
//   - a: Reason to return if cond is true
//   - b: Reason to return if cond is false
//
// Returns:
//   - a if cond is true, b otherwise
func ifThenReason(cond bool, a, b Reason) Reason {
	if cond {
		return a
	}
	return b
}
