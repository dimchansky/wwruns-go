package wwruns

import (
	"fmt"
	"strings"
)

// CanDetect reports, for this result's counts, significance level and method, whether the test could
// detect each kind of deviation at all.
//
// clustering is true if the most clustered possible order (2 runs) would be rejected; alternation is
// true if the most alternating possible order (the maximum number of runs) would be rejected. With few
// values of one kind, one or both directions can be impossible to detect: the test can then say nothing
// about that direction, whatever the data. "Detectable" does not mean "likely to be detected": with
// little data the test can still miss real effects.
//
// For MethodExact a direction is undetectable exactly when its critical bound is a sentinel
// (CriticalLower == 1 or CriticalUpper == N+2). For MethodNormal the extreme run count is evaluated with
// the same continuity-correction setting and compared with Alpha. MethodDegenerate returns (false, false).
func (r Result) CanDetect() (clustering, alternation bool) {
	switch r.Method {
	case MethodExact:
		if r.CriticalLower == 0 || r.CriticalUpper == 0 {
			return false, false
		}
		return r.CriticalLower != 1, r.CriticalUpper != r.N+2
	case MethodNormal:
		if r.N1 <= 0 || r.N2 <= 0 || !validAlpha(r.Alpha) {
			return false, false
		}
		rMin, rMax := runsSupport(r.N1, r.N2)
		E, Var := computeExpectedAndVariance(r.N1, r.N2, r.N)
		low := computeNormalApproximation(r.N1, r.N2, r.N, rMin, E, Var, r.Alpha, r.ContinuityCorrection)
		high := computeNormalApproximation(r.N1, r.N2, r.N, rMax, E, Var, r.Alpha, r.ContinuityCorrection)
		return low.Reject, high.Reject
	default:
		return false, false
	}
}

// Interpretation returns the result in plain words: what was found, at which p-value and significance
// level, and what the result does not show. It is meant for people and reports, not for parsing; the
// wording may change between versions. Base program logic on Reject, Why and CanDetect instead.
func (r Result) Interpretation() string {
	if r.Method == MethodUnknown {
		return "No test was run (zero Result)."
	}
	if r.Method == MethodDegenerate {
		return "Only one kind of value is present, so the test cannot be applied."
	}
	stats := fmt.Sprintf("%s, α = %g", formatP(r.PValue), r.Alpha)
	counts := fmt.Sprintf("With N1 = %d, N2 = %d", r.N1, r.N2)

	if r.Reject {
		switch r.Why {
		case ReasonTooFew:
			return "The two kinds of value are more clustered than would be expected if every ordering were " +
				"equally likely (too few runs; " + stats + "). Possible causes: bursts, a trend or level shift, " +
				"values that persist from one step to the next, or data sorted or grouped before testing; " +
				"this test does not tell which."
		case ReasonTooMany:
			return "The two kinds of value alternate more than would be expected if every ordering were " +
				"equally likely (too many runs; " + stats + "). Possible causes: systematic switching " +
				"(for example round-robin or alternating machines) or over-correction."
		}
	}

	var b strings.Builder
	clustering, alternation := r.CanDetect()
	switch {
	case clustering && alternation:
		b.WriteString("Not enough evidence of clustering or alternation (" + stats + "). This does not show " +
			"that the order is random; the test only looks at the order of the two kinds of value, not at " +
			"how many there are of each.")
	case !clustering && !alternation:
		b.WriteString(counts + ", there are too few values of one or both kinds for this test to detect " +
			"anything at this α (" + stats + ").")
	default:
		missing, other := "clustering", "alternation"
		if clustering {
			missing, other = "alternation", "clustering"
		}
		b.WriteString("Not enough evidence of " + other + " (" + stats + "). " + counts +
			", no ordering of these values would count as " + missing + " at this α, so this result says " +
			"nothing about " + missing + ".")
	}
	if r.MidP && r.PValue <= r.Alpha {
		b.WriteString(" (The decision uses the exact critical bounds; the p-value shown is the mid-p value, " +
			"for information.)")
	}
	return b.String()
}

// formatP prints a p-value with three significant digits, never as "p = 0".
func formatP(p float64) string {
	if p <= 0 {
		return "p < 1e-300"
	}
	return fmt.Sprintf("p = %.3g", p)
}
