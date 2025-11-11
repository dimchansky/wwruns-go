// Package wwruns implements the Wald–Wolfowitz runs test: given a sequence of two kinds of value
// in their real order (ok/failed requests, heads/tails, measurements above/below the median), does
// the order look like a fair shuffle, or do the values cluster or alternate more than a shuffle would?
//
// A run is a stretch of equal values in a row: ok ok failed failed failed ok has 3 runs. Too few runs
// means the values come in clusters (bursts, trends, persistence); too many means they alternate
// (strict switching). The test checks the ORDER only, not the mix: a coin that lands heads 80% of the
// time but in a well-mixed order is not flagged.
//
// Typical use: call Test, then read Result.Reject and Result.Why for the decision and
// Result.Interpretation for a plain-language explanation; Result.CanDetect tells whether the sample is
// large enough to detect each direction at all. The test needs only three numbers, the Counts N1, N2
// and Runs: build them with CountLabels (two named values), Counter (any source, one value at a time),
// or CountAboveBelowMedian / CountAboveBelow (numbers), or fill them in directly. The default method is
// exact and fast, so usually no tuning is needed (see Methods).
// See the README for scenarios, how to read the result, and common mistakes.
//
// Not a good fit: event timestamps grouped into time slots (use count/dispersion tests), more than two
// categories, judging whether proportions are right, or certifying a random number generator (use a
// test suite such as NIST SP 800-22). Failing to reject never shows that data are random.
//
// For statisticians: the test is two-sided and conditional on the counts N1 and N2; under H0 every
// ordering of the N1 "true" and N2 "false" values is equally likely, and the number of runs R has a
// known distribution.
//
// # Methods
//
// Test uses:
//   - Exact (the default whenever both kinds are present and σ = √Var[R] ≤ 10⁵): the exact
//     distribution of R, with table-style critical bounds as in Swed & Eisenhart (1943). Z is NaN.
//   - Normal (the default for σ > 10⁵; can be forced with WithMethod(MethodNormal) when
//     N1 > 10 and N2 > 10): a z statistic with a continuity correction by default;
//     WithContinuityCorrection(false) gives the uncorrected statistic of the NIST/SEMATECH
//     e-Handbook, section 1.3.5.13.
//   - Degenerate (only one category present): PValue 1, never rejects; selecting the normal
//     method on such input is an error.
//
// Counts may describe up to N = 2^53 values. With σ = √Var[R] (about √N/2 for balanced counts):
//   - N ≤ 10 000 or min(N1, N2) ≤ 2000: the exact distribution in exact integer arithmetic (at most
//     about 35 ms on a laptop, at 5000/5000), bit-exact.
//   - otherwise, while σ ≤ 10⁵ (N up to about 4·10¹⁰ for balanced counts): the same distribution in
//     double-double arithmetic (about 106 bits), walking only the terms that matter, in constant
//     memory (about 10 ms at 5·10⁶ + 5·10⁶, about 1 s at the limit). Its decisions (Reject, Why,
//     CriticalLower, CriticalUpper) always equal the integer computation: every comparison that
//     decides a bound is checked against a rigorous rounding-error bound (about 1e-22 relative) and
//     recomputed in integers if too close to call, which needs α within about 1e-22 (relative) of a
//     tail probability. PValue has a relative error below 1e-15 while p ≥ 1e-300; smaller p-values may
//     be reported as 0. α below 1e-200 always takes the integer path.
//   - σ > 10⁵: the normal approximation (Method reports MethodNormal). There its p-value agrees with
//     the exact one to about 1e-5 relative or better for moderate |Z| (balanced counts: about 1e-8),
//     less in the far tails of unbalanced counts (about 2e-4 at |Z| = 8); Reject can differ from the
//     exact decision only when p is that close to α.
//
// If integers would be needed beyond a cost budget of a second or two (α below 1e-200, or within
// 1e-22 of a tail, at sizes where integers are expensive), Test returns an error instead of
// running for hours. WithMethod(MethodExact) always uses integers
// (bit-exact p; seconds for balanced samples beyond N ≈ 50 000, the cost grows with the square of the
// smaller count) and returns an error beyond the same budget.
//
// The normal approximation's accuracy depends on σ, not on the counts: with a rare kind in a very long
// series (for example 3000 among 10⁷ values, σ ≈ 1.9) its p-value is far too small. That is why it is
// used by default only for σ > 10⁵.
//
// Without mid-p the exact decision is conservative (the actual rejection rate is at most α,
// because R is discrete); WithMidP reports a less conservative p-value without changing Reject.
//
// # Input
//
// Test takes Counts: N1 values of the first kind, N2 of the second and Runs, the number of maximal
// stretches of equal values in the real order. Nothing else about the sequence matters to the test, so
// no array is needed:
//   - CountLabels counts a slice of two named values (strings, ints, bools, any comparable type);
//     you say which one is counted in N1, and any other value is an error naming its index;
//   - Counter counts any source one value at a time in constant memory (a file read line by line,
//     database rows, an iterator); check the source's own error before testing;
//   - CountAboveBelow and CountAboveBelowMedian count numbers above (N1) or below (N2) a threshold or
//     the median, skipping ties;
//   - counts computed elsewhere (by hand, in SQL) can be filled in directly; Test checks that
//     they can come from a real sequence.
//
// Options (WithAlpha, WithMidP, WithContinuityCorrection, WithMethod) configure only the test:
//
//	c, err := wwruns.CountLabels(requests, "failed", "ok")
//	if err != nil { ... }
//	res, err := wwruns.Test(c, wwruns.WithAlpha(0.01))
//
// # Interpreting the result
//
// Reject and Why are the decision. For the exact method they come from the critical bounds
// (reject when R ≤ CriticalLower or R ≥ CriticalUpper); PValue is reported alongside and,
// without mid-p, leads to the same decision up to float64 rounding. Failing to reject is not
// evidence of randomness, and the test only detects clustering or alternation.
package wwruns
