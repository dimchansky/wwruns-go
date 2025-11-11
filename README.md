# wwruns-go

[![Go Reference](https://pkg.go.dev/badge/github.com/dimchansky/wwruns-go.svg)](https://pkg.go.dev/github.com/dimchansky/wwruns-go)
[![CI](https://github.com/dimchansky/wwruns-go/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/dimchansky/wwruns-go/actions/workflows/ci.yml)
[![Coverage Status](https://coveralls.io/repos/github/dimchansky/wwruns-go/badge.svg?branch=main)](https://coveralls.io/github/dimchansky/wwruns-go?branch=main)
[![Go Version](https://img.shields.io/github/go-mod/go-version/dimchansky/wwruns-go)](go.mod)
[![License](https://img.shields.io/github/license/dimchansky/wwruns-go)](LICENSE)

A small, dependency-free Go library for the **Wald–Wolfowitz runs test**. It answers one question:

> Given a sequence of two kinds of value **in their real order**, does the order look like a fair
> shuffle — or do the values cluster together, or alternate, more than a shuffle would?

```bash
go get github.com/dimchansky/wwruns-go
```

Requires Go ≥ 1.24. The import path is `github.com/dimchansky/wwruns-go`; the package name is `wwruns`.

The first half of this page needs no statistics background. The [reference](#reference) at the end
gives the exact conventions, formulas and validation for statisticians.

## The idea in one minute

A **run** is a stretch of equal values in a row:

```
ok ok | failed failed failed | ok        → 3 runs
H | T | H | T | H | T                    → 6 runs
```

If you shuffle the same values randomly, the number of runs lands in a predictable range. The test
compares your run count with that range:

- **too few runs** — the values come in clusters: bursts of failures, a trend, values that persist
  from one step to the next;
- **too many runs** — the values alternate: strict switching, round-robin, over-correction;
- **in the usual range** — the test found nothing unusual. This does **not** prove the order is random.

The test looks only at the **order**, not at the **mix**: a coin that lands heads 80% of the time but in
a well-mixed order is not flagged ([`ExampleTest_coinFlips`](example_test.go)).

## Is it the right tool?

**Good fit — one outcome per item, in order:**

- requests in time order marked ok / failed — do failures come in bursts?
- coin flips or bits from a generator — any streaks or forced alternation?
- parts off a production line marked good / defective;
- measurements coded as above / below their median or a target — do highs and lows come in stretches?

**Poor fit — use something else:**

| Your question | Better tool |
|---|---|
| Event *timestamps* grouped into time slots (results depend on the slot width) | count or dispersion tests (do counts per interval vary more than chance?), inter-arrival analysis |
| Is the proportion right (is 80% heads plausible for a fair coin?) | a binomial / proportion test |
| Is a random number generator good? | a test suite: NIST SP 800-22, Dieharder, TestU01 (this test is one weak check) |
| Does each value depend on the previous ones? | autocorrelation / Ljung–Box test |
| Is there a steady upward or downward trend? | Mann–Kendall test |
| Do two groups differ? | Mann–Whitney (are values in one group typically larger?), Kolmogorov–Smirnov (do the distributions differ at all? for continuous measurements) |
| More than two categories | not supported; merging them into two loses information |

## Quick start

```go
import wwruns "github.com/dimchansky/wwruns-go"

requests := []string{"ok", "ok", "failed", "failed", "failed", "ok" /* … in time order */}

c, err := wwruns.CountLabels(requests, "failed", "ok") // N1 = failed, N2 = ok
if err != nil {
	// a value that is neither "failed" nor "ok"; the message names its index
}
res, err := wwruns.Test(c)
if err != nil {
	// empty input or an invalid option
}
fmt.Println(res.Reject, res.Why)     // the decision, e.g. "true too few"
fmt.Println(res.Interpretation())    // the result in plain words
```

From [`ExampleResult_Interpretation`](example_test.go) — 8 failures among 30 requests, 6 of them in a row:

```
failed=8 ok=22 runs=7
can detect clustering=true alternation=false
reject=true (too few runs)
The two kinds of value are more clustered than would be expected if every ordering were equally
likely (too few runs; p = 0.0158, α = 0.05). Possible causes: bursts, a trend or level shift, values
that persist from one step to the next, or data sorted or grouped before testing; this test does not
tell which.
```

The test needs only three numbers — how many values of each kind (`N1`, `N2`) and how many runs — so no
copy of your data is made. Options go after them: `wwruns.Test(c, wwruns.WithAlpha(0.01))`.

Data that is not in memory — a file read line by line, database rows, an iterator — is counted one value
at a time with `Counter`, in constant memory ([`ExampleCounter`](example_test.go)):

```go
var k wwruns.Counter
for sc.Scan() { // e.g. a bufio.Scanner over a log file
	k.Add(sc.Text() == "failed")
}
if err := sc.Err(); err != nil {
	return err // don't test half a file
}
res, err := wwruns.Test(k.Counts())
```

Counts computed elsewhere (by hand, or in SQL) go in directly and are checked for consistency
([`ExampleCounts`](example_test.go)): `wwruns.Test(wwruns.Counts{N1: 812, N2: 99_188, Runs: 1590})`.

## Preparing your data

1. **Keep the real order** (time, position on the line). Sorting destroys the signal: sorted data
   always has 2 runs.
2. **One value per item.** Don't aggregate (e.g. per minute) unless that is what you want to test.
3. **Handle missing values first** — drop or fill them deliberately; the test cannot skip items.
4. **Turn the data into two kinds of value and count them:**
   - two named values (strings, ints, bools, …): `wwruns.CountLabels(xs, "failed", "ok")` — you say
     which one is counted in `N1`, and any other value is an error that names its index
     ([`ExampleCountLabels`](example_test.go)); for a `[]bool` use `CountLabels(b, true, false)`;
   - any other rule, or data that arrives one value at a time: `Counter.Add(rule(x))` in a loop;
   - **numbers:** `wwruns.CountAboveBelowMedian(xs)` counts each value as above/below the median, or
     `wwruns.CountAboveBelow(xs, target)` as above/below a target. Values exactly equal to the median or
     target are skipped (they are neither above nor below), so their neighbours become adjacent
     ([`ExampleCountAboveBelowMedian`](example_test.go)). Integers: convert to `[]float64` first.

Which kind you count in `N1` does not change the decision; it only decides which count is reported as
`N1`.

## Reading the result

- **`Reject` and `Why`** are the decision. `Why` is `ReasonTooFew` (clustered) or `ReasonTooMany`
  (alternating) when `Reject` is true. If you only care about one direction (e.g. bursts), act only on
  that `Why`.
- **`Interpretation()`** explains the result in plain words. Rewrite it with your own labels for a
  report, keeping its hedges: *"Failures are more clustered than would be expected if every ordering
  were equally likely (p = 0.016, α = 0.05); this could be bursts, a trend or a level shift."* Its wording
  may change between versions — don't parse it.
- **`CanDetect()`** tells whether this sample could detect clustering / alternation **at all**. With few
  values of one kind, one or both directions can be impossible: then the result says nothing about that
  direction. For example with 8 failures among 30 requests the test can detect bursts but never
  alternation.
- **`PValue`.** Imagine shuffling your values into a random order many times. `PValue` is about twice
  the share of shuffles whose run count is at least as far out as yours *in the same direction* — as
  few runs or fewer if you have few, as many or more if you have many (capped at 1; approximate for the
  normal method; with mid-p slightly smaller). A small `PValue` means your order would be unusual for a
  shuffle. **It is not the probability that your data are random.** `PValue ≤ Alpha` rejects; you can
  also simply rely on `Reject`.
- **`Summary()`** prints a full report: a plain-language line first, then the details.

### Words to use — and to avoid

| Situation | Say | Don't say |
|---|---|---|
| `Reject`, too few runs | "more clustered than expected under random ordering (p = …)" | "it's a trend" (the test can't tell bursts from trend from persistence) |
| `Reject`, too many runs | "alternates more than expected under random ordering" | "it's very random" |
| not rejected | "not enough evidence of clustering or alternation (p = …)" | "the data are random", "passed", "no evidence" |
| any p-value | "this order would be unusual for a random shuffle" | "p is the probability the data are random" |
| `CanDetect` false | "too few values of one kind to say anything about …" | "no alternation" |

### Choosing α and repeated checks

`Alpha` (default 0.05) is the false-alarm rate you accept: on perfectly shuffled data the test rejects
at most about 1 time in 20 (often less for small samples). Choose it **before** looking at the data.
If you run the check many times — every day, on many servers, on sliding windows — false alarms add
up: for `k` checks, use `α/k` (e.g. `WithAlpha(0.05/20)` for 20 servers), and don't keep re-running
until something rejects.

### How much data?

You need enough values **of the rarer kind**. With 4 of each, nothing can ever be significant at
α = 0.05 ([`ExampleResult_Summary`](example_test.go)); with 8 failures in 30 requests, bursts can be
detected but alternation cannot. `CanDetect()` tells you for your data. "Detectable" still doesn't mean
"likely to be detected": small samples miss real effects. With only one or two values of a kind, a
result mostly reflects where those few values sit (e.g. a single failure at the very start counts as
"clustered"), not a real pattern.

### Knobs you can leave alone

Leave `WithMidP`, `WithContinuityCorrection` and `WithMethod` at their defaults unless you know why.
The default method is exact (no approximation) for anything up to tens of billions of values and takes
at most about a second (milliseconds for typical sizes); beyond that it switches to an approximation that
is accurate to about 1e-5 or better there. The only cost that grows with your data is counting it.

### Common mistakes

- Concluding "random" from a non-rejection.
- Testing sorted or grouped data.
- Testing data that persists by nature (daily temperatures, stock prices): they are almost always
  "clustered" — true, but probably not the question you meant.
- Using it to check proportions or to certify a random generator.
- Running many checks at α = 0.05 and reporting the one that "fired".
- Picking the threshold, coding or α after looking at the results.

## Scenarios

- **Request log, bursts of failures** — [`ExampleResult_Interpretation`](example_test.go): one ok/failed
  per request in time order, `wwruns.CountLabels(requests, "failed", "ok")`, act on `Why == ReasonTooFew`.
- **Coin flips / bits** — [`ExampleTest_coinFlips`](example_test.go): order only; check the
  proportion separately.
- **Process measurements** — [`ExampleCountAboveBelowMedian`](example_test.go): above/below the median (or a
  target with `CountAboveBelow`); too few runs = highs and lows come in stretches (drift, level shift).
- **Strict alternation** — [`ExampleTest_alternating`](example_test.go): two machines taking turns.
- **Two samples (the classic use, with caveats).** To ask whether two samples come from the same
  distribution: pool them, sort by value, label each value by its group, and run the test on the labels.
  Only a *too few runs* result counts as evidence that the samples differ; a *too many runs* result means
  nothing here. Using the default two-sided test this way is conservative — a real difference is less
  likely to be found. If values tie across groups, the run count depends on how ties are ordered: report
  the results with ties broken to give the fewest and the most runs. The test has little power; prefer
  Mann–Whitney or Kolmogorov–Smirnov.

## Glossary

| Term | Meaning |
|---|---|
| run | a stretch of equal values in a row |
| N1, N2 | how many values of each kind (`true` / `false` after conversion) |
| H0 (null hypothesis) | "every ordering of these values is equally likely" — what the test tries to reject |
| reject / not reject | the order is / is not unusual enough to doubt H0 at level α |
| α, significance level | the false-alarm rate you accept, 0.05 by default |
| p-value | see [Reading the result](#reading-the-result) |
| two-sided | both directions (too few and too many runs) are tested |
| critical bounds | for the exact method: reject when runs ≤ lower bound or ≥ upper bound |
| sentinel bound | a bound of 1 or N+2: outside the possible run counts, that direction can never be detected |
| exact / normal method | exact counting (the default up to tens of billions of values); a bell-curve approximation beyond that or on request |
| continuity correction | a small adjustment that makes the normal approximation closer to the exact answer |
| mid-p | a less conservative way to *report* the exact p-value; does not change the decision |

## Reference

### Methods

| Method | Used by default when | Decision |
|---|---|---|
| `MethodExact` | both kinds present and `σ = √Var[R] ≤ 10⁵` | `R ≤ CriticalLower` or `R ≥ CriticalUpper` |
| `MethodNormal` | `σ > 10⁵` (or selected with `WithMethod`, which needs `N1 > 10` and `N2 > 10`) | `PValue ≤ Alpha` |
| `MethodDegenerate` | only one category present | never rejects, `PValue = 1` |

The test is two-sided and conditional on `N1`, `N2`: under H0 all `C(N, N1)` orderings are equally likely.

- **Exact.** The distribution of the run count (Swed & Eisenhart 1943, eq. 1). `CriticalLower` L is the largest `r` with `P(R ≤ r) ≤ α/2`, `CriticalUpper` U the smallest `r` with
  `P(R ≥ r) ≤ α/2`; α is taken as its shortest decimal (0.05 is exactly 1/20). `PValue` is the smaller
  tail doubled, capped at 1 (mid-p: `2·tail − P(R = r)`). In terms of Swed & Eisenhart's Table II,
  `L = u_{α/2}` (blank cell → `1`) and `U = u_{1−α/2} + 1`, except `U = N+2` when `u_{1−α/2}` is the
  largest possible run count. The test is conservative: its real size is at most α.
- **Normal.** `Z = sign(R−E)·max(|R−E| − 0.5, 0)/σ` by default (continuity-corrected; `Z = 0`, `p = 1`
  when `|R−E| ≤ 0.5`). `WithContinuityCorrection(false)` gives `Z = (R−E)/σ`, the statistic of the
  [NIST/SEMATECH e-Handbook, 1.3.5.13](https://itl.nist.gov/div898/handbook/eda/section3/eda35d.htm).
  `PValue = 2·(1 − Φ(|Z|))`, computed as `erfc(|Z|/√2)` so the tail keeps full precision; it is 0 only
  below the float64 range (≈ 1e-308).
- **How the exact distribution is evaluated.** `Counts` may describe up to `N = 2^53` values (every
  count then converts to `float64` exactly). Let `m = min(N1, N2)` and `σ = √Var[R]` (≈ `√N/2` when
  balanced, ≈ `2·N1/√N` when `N1 ≪ N2`).
  - `N ≤ 10 000` or `m ≤ 2000`: exact integer arithmetic (all run counts streamed over the common
    denominator `C(N, N1)`); cost ≈ `m²·log(N/m)`, at most ≈ 35 ms (5000/5000) on a laptop; bit-exact.
  - otherwise, while `σ ≤ 10⁵` (balanced `N` up to ≈ 4·10¹⁰): the same distribution in double-double
    arithmetic (≈ 106 bits). Starting near the mean it walks outward, multiplying by the exact ratio of
    consecutive terms with a separate binary exponent, and stops where terms fall below 2⁻¹¹⁰⁰ of the
    largest (the terms are log-concave, so nothing larger follows). It makes three passes (total, lower
    tails, upper tails) in constant memory, ≈ 120·σ steps: ≈ 0.1 ms at 2001/97 999, ≈ 10 ms at
    5·10⁶/5·10⁶, ≈ 1 s at the limit. The probabilities are normalised by the sum of the visited terms,
    so `C(N, N1)` is never needed. **Decisions are exact:** every comparison that decides
    `CriticalLower` or `CriticalUpper` is checked against a rigorous rounding-error bound
    (`τ = 1e-30 + 2⁻¹⁰⁶·128·(2·steps + terms + 16)`, ≈ 1e-22 at the limit) against the exact
    double-double value of α/2, and the integer computation is used when it is too close to call —
    which needs α within about 1e-22 (relative) of a tail probability. `PValue` has a
    relative error below 1e-15 for `p ≥ 1e-300`; smaller values may come out as 0. α below 1e-200 always
    uses integers.
  - `σ > 10⁵` (both counts above ≈ 2·10¹⁰): the normal approximation. There its p-value agrees with the
    exact one to about 1e-5 relative or better for moderate `|Z|` (balanced counts: ≈ 1e-8), less in
    the far tails of unbalanced counts (≈ 2e-4 at `|Z| = 8`); `Reject` can differ from the exact
    decision only when p is that close to α.

  If integers would be needed beyond a cost budget of a second or two (α below 1e-200, or within 1e-22
  of a tail, at sizes where integers are expensive), `Test` returns an error instead of running for
  hours. With the exact method `Z` is `NaN` and `ContinuityCorrection` is `false`.
- **Selecting a method.** `WithMethod(wwruns.MethodExact)` always uses integers (bit-exact `PValue`); balanced
  samples take seconds beyond `N ≈ 50 000`, and beyond the cost budget it returns an error.
  `WithMethod(wwruns.MethodNormal)` requires `N1 > 10` and `N2 > 10`, for example to reproduce a NIST
  or textbook z value.
- **Why the normal approximation is not the default for smaller σ.** Its accuracy depends on σ, not on the counts. For
  `N1 ≪ N2`, `σ ≈ 2·N1/√N`; when σ is small (a rare kind in a very long series) its p-value is far too
  small: at (2001, 10⁷), σ ≈ 1.3, an observed R = 3999 gives normal p ≈ 0.03 against exact p ≈ 0.12. It
  becomes accurate around σ ≥ 30. Measured at α = 0.05 with continuity correction and `N1 ≤ 60`, it
  rejects where the exact method does not when the rarer kind is under ~40% of the data; without
  continuity correction it is anti-conservative even for balanced counts.
- **Discreteness.** Without mid-p the exact decision is conservative (real size at most α). With
  `WithMidP` the reported `PValue` can fall to α or below while `Reject` stays false;
  `Interpretation()` then says so.
- **One direction only.** To test one direction at level `a` decided before seeing the data, use
  `WithAlpha(2a)` and act only on `Reject` with `Why` equal to that direction. `Interpretation()` and
  `Summary()` then describe the two-sided test at `2a`, and `PValue/2` is the one-sided p only when the
  smaller tail (the side `PValue` was computed from) is the chosen side and `PValue < 1`.

### Result fields

| Field / method | Meaning |
|---|---|
| `Method` | which method produced the result |
| `N1`, `N2`, `N`, `Runs` | counts after conversion and the observed number of runs |
| `Expected`, `Variance` | `E[R] = 1 + 2·N1·N2/N`, `Var[R]` (exact and normal; `NaN` for degenerate) |
| `Z`, `ContinuityCorrection` | normal method only (`Z` is `NaN` otherwise) |
| `MidP` | whether `PValue` is the mid-p value (exact method with `WithMidP`) |
| `PValue` | two-sided p-value as defined above; a `float64` |
| `Alpha`, `Reject`, `Why` | the decision |
| `CriticalLower`, `CriticalUpper` | exact method only (`0` otherwise); 1 / N+2 are sentinels |
| `CanDetect()` | whether the most extreme possible order in each direction would be rejected by the method used |
| `Interpretation()`, `Summary()`, `String()` | plain-language sentence; full report; one line for logs (not a parsing contract) |

Printed tables show sentinels differently: Table II leaves such a lower cell blank and prints the
largest possible run count as the upper value. Without mid-p, `Reject` agrees with `PValue ≤ Alpha` (up to
float64 rounding); `WithMidP(true)` lowers only the reported `PValue`, so `PValue ≤ Alpha` with
`Reject == false` is possible ([`ExampleWithMidP`](example_test.go)).

### Input

`Test(c Counts, opts ...Option)` takes `Counts{N1, N2, Runs}`: the values of each kind and the
number of maximal runs in the real order. It returns an error unless the counts can come from a real
sequence: `N1, N2 ≥ 0`, `1 ≤ N ≤ 2^53`, `Runs == 1` when one kind is absent and `2 ≤ Runs ≤ rMax`
otherwise. Ways to get them:

| Helper | Rule | Errors |
|---|---|---|
| `Counter` (`Add(v bool)`, `Counts()`) | one value at a time, constant memory; zero value ready | none (check your source's error) |
| `CountLabels[T comparable](xs, positive, negative)` | `==` with the labels | a label that can never match (`NaN`, or an incomparable value inside an interface); equal labels; any other value (index and value named) |
| `CountAboveBelow(xs, threshold)` | `x > threshold`; ties skipped | `NaN` (index named); nothing left |
| `CountAboveBelowMedian(xs)` | as above, threshold = sample median (needs all data) | empty, `NaN`, undefined median, all equal |

`CountLabels` uses Go's `==`: pointers compare by address, interface values by dynamic type and value
(`int64(1)` is not `1`), and `+0 == −0`. Use `Counter` for any other rule.

### Options

| Option | Default | Effect |
|---|---|---|
| `WithAlpha(a)` | `0.05` | significance level; must be finite and in `(0, 1)` |
| `WithMidP(on)` | `false` | mid-p adjustment of the reported exact `PValue` |
| `WithContinuityCorrection(on)` | `true` | continuity correction of the normal statistic |
| `WithMethod(m)` | automatic | select `MethodExact` or `MethodNormal` |

Options are applied in order; `nil` options are skipped; the first invalid option's error is returned.

### Errors

Two conditions can be matched with `errors.Is`:

| Sentinel | When | What to do |
|---|---|---|
| `ErrInvalidCounts` | `Counts` that cannot come from a sequence (negative, empty, `N > 2^53`, impossible `Runs`) | fix the counts (e.g. the SQL that produced them) |
| `ErrTooExpensive` | an exact computation beyond the cost budget: `WithMethod(MethodExact)` on a large sample, or at large sizes α below 1e-200 or within ~1e-22 of a tail | use the default method, `WithMethod(MethodNormal)`, or a different α |

Other errors (invalid options, a selected normal method on too small or one-kind samples, values the
count helpers cannot count — the message names the index) are plain. All messages start with `wwruns:`
and are not a contract.

### How the numbers are validated

The test suite checks the library against references that share no code with it:

- the runs distribution by brute-force enumeration of all arrangements (`N ≤ 20`) and by an
  independent dynamic program (`N1, N2 ≤ 40`): PMF, moments, p-values (incl. mid-p), bounds and
  decisions ([`reference_test.go`](reference_test.go), [`validation_test.go`](validation_test.go));
- every cell of Table II (critical values at α = 0.01, 0.02, 0.05, 0.10 for `m ≤ n ≤ 20`) and the
  worked examples of Swed, F. S. & Eisenhart, C. (1943), *Tables for Testing Randomness of Grouping
  in a Sequence of Alternatives*, Ann. Math. Statist. 14(1), 66–87 (`TestSwedEisenhartTableII`).
  1518 of 1520 cells match as printed; the two that do not (m=3, n=14, u.025 and m=7, n=20, u.95)
  contradict the paper's own definition and its Table I, and are documented in the test;
- the LEW.DAT example of the NIST/SEMATECH e-Handbook (`TestNISTHandbookExample`);
- values published by other software (`TestCrossCheckOtherSoftware`): the built-in tests of GNU Octave's
  `runstest` (exact p = 0.008562 for LEW.DAT), the two worked examples of the SPSS Exact Tests manual
  (exact, asymptotic and point probabilities), and the test of Julia's HypothesisTests.jl
  (z = −31.575, p = 8.052e-219). SPSS defines the two-sided exact p as `P(|R − E| ≥ |r − E|)`, this
  library (like Octave and MATLAB) as the smaller tail doubled: they agree for symmetric cases
  (12/12: 0.301) and differ for skewed ones (6/4, R = 3: SPSS 0.071, here 0.095); both are checked;
- the double-double evaluation against the DP reference (`N1, N2 ≤ 40`, including tiny and large α)
  and against the integer computation at large sizes up to 2001/10⁷, plus checks that the error guard
  falls back to integers at exact ties at every decisive tail ([`exactfloat_test.go`](exactfloat_test.go));
- the validation of `Counts` (overflow, impossible run counts) and the policy for huge counts up to
  `2^53` ([`input_test.go`](input_test.go));
- the accuracy of the normal approximation against the exact p-value (`TestNormalApproximationAccuracy`);
- bit-identical results between the integer streaming implementation and the earlier closed-form one
  ([`oracle_test.go`](oracle_test.go)).

### Limitations and other tools

- Two-sided test only (see "One direction only" above).
- Failing to reject is not evidence of randomness; the test detects only clustering or alternation in the
  order, not the proportion of each kind.
- The normal approximation (the default only for σ > 10⁵, where it is accurate) is, when forced on
  smaller samples, anti-conservative when `Var[R]` is small (a rare kind in a very long series) and for
  unbalanced counts generally.
- Similarly named tests are different: NIST SP 800-22's "Runs" test (with a proportion pre-test),
  "runs up and down", and "longest run" tests. Other implementations differ in continuity correction and
  in how the two-sided p-value is formed, so their p-values can differ slightly — for example R's
  `tseries::runs.test` or `randtests::runs.test`, or statsmodels' `runstest_1samp`.

## License

MIT, see [LICENSE](LICENSE).
