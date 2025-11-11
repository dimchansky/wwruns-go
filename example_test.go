package wwruns_test

import (
	"bufio"
	"fmt"
	"slices"
	"strings"

	wwruns "github.com/dimchansky/wwruns-go"
)

// The plant example from Swed & Eisenhart (1943): 5 diseased (D) among 20 healthy (H)
// plants in a row form only 5 groups.
func ExampleTest() {
	row := strings.Split("HHHHHHHHHHDHDDDDHHHHHHHHH", "")

	c, err := wwruns.CountLabels(row, "D", "H") // N1 = diseased, N2 = healthy
	if err != nil {
		fmt.Println("error:", err)
		return
	}
	res, err := wwruns.Test(c)
	if err != nil {
		fmt.Println("error:", err)
		return
	}
	fmt.Printf("method=%v N1=%d N2=%d runs=%d\n", res.Method, res.N1, res.N2, res.Runs)
	fmt.Printf("reject if R <= %d or R >= %d\n", res.CriticalLower, res.CriticalUpper)
	fmt.Printf("p=%.4f reject=%v (%v runs)\n", res.PValue, res.Reject, res.Why)
	// Output:
	// method=exact N1=5 N2=20 runs=5
	// reject if R <= 5 or R >= 27
	// p=0.0367 reject=true (too few runs)
}

// CountLabels says which value is counted in N1 and rejects anything else, naming its index.
func ExampleCountLabels() {
	c, err := wwruns.CountLabels([]string{"ok", "failed", "failed", "ok"}, "failed", "ok")
	fmt.Printf("%+v %v\n", c, err)

	_, err = wwruns.CountLabels([]string{"ok", "failed", "timeout"}, "failed", "ok")
	fmt.Println("unexpected value rejected:", err != nil) // the message names "timeout" and index 2
	// Output:
	// {N1:2 N2:2 Runs:3} <nil>
	// unexpected value rejected: true
}

// Counter counts any source one value at a time in constant memory, here a stream read line by line;
// check the source's own error before testing.
func ExampleCounter() {
	log := strings.NewReader("ok\nok\nfailed\nfailed\nfailed\nok\nok\nfailed\n")
	var k wwruns.Counter
	sc := bufio.NewScanner(log)
	for sc.Scan() {
		k.Add(sc.Text() == "failed")
	}
	if err := sc.Err(); err != nil {
		fmt.Println("error:", err)
		return
	}
	fmt.Printf("%+v\n", k.Counts())
	// Output:
	// {N1:4 N2:4 Runs:4}
}

// Counter also consumes an iterator (iter.Seq) with a range loop.
func ExampleCounter_iterator() {
	var k wwruns.Counter
	for v := range slices.Values([]bool{true, false, false, true}) {
		k.Add(v)
	}
	fmt.Printf("%+v\n", k.Counts())
	// Output:
	// {N1:2 N2:2 Runs:3}
}

// Counts computed elsewhere (by hand, or in SQL with window functions) go straight into Test; they
// are checked for consistency.
func ExampleCounts() {
	res, err := wwruns.Test(wwruns.Counts{N1: 812, N2: 99_188, Runs: 1590})
	if err != nil {
		fmt.Println("error:", err)
		return
	}
	fmt.Printf("method=%v reject=%v (%v runs) p=%.3g\n", res.Method, res.Reject, res.Why, res.PValue)

	_, err = wwruns.Test(wwruns.Counts{N1: 3, N2: 5, Runs: 9}) // at most 7 runs are possible
	fmt.Println("impossible counts rejected:", err != nil)
	// Output:
	// method=exact reject=true (too few runs) p=0.000312
	// impossible counts rejected: true
}

// The normal statistic is continuity-corrected by default; the NIST e-Handbook uses the
// uncorrected one. The default method is exact, so force the normal method to reproduce a
// textbook z value.
func ExampleWithContinuityCorrection() {
	c := wwruns.Counts{N1: 15, N2: 15, Runs: 10} // AAABBB repeated 5 times
	normal := wwruns.WithMethod(wwruns.MethodNormal)

	corrected, _ := wwruns.Test(c, normal)
	plain, _ := wwruns.Test(c, normal, wwruns.WithContinuityCorrection(false))
	fmt.Printf("runs=%d E=%.3f\n", corrected.Runs, corrected.Expected)
	fmt.Printf("corrected:   Z=%.4f p=%.4f\n", corrected.Z, corrected.PValue)
	fmt.Printf("uncorrected: Z=%.4f p=%.4f\n", plain.Z, plain.PValue)
	// Output:
	// runs=10 E=16.000
	// corrected:   Z=-2.0439 p=0.0410
	// uncorrected: Z=-2.2297 p=0.0258
}

// Mid-p changes only the reported p-value; the decision still comes from the critical bounds.
func ExampleWithMidP() {
	// 5 true, 5 false, 3 runs: the critical bounds are R <= 2 or R >= 10.
	c, _ := wwruns.CountLabels([]bool{true, true, true, false, false, false, false, false, true, true}, true, false)

	res, _ := wwruns.Test(c, wwruns.WithMidP(true))
	fmt.Printf("mid-p=%.4f alpha=%.2f reject=%v\n", res.PValue, res.Alpha, res.Reject)
	fmt.Printf("bounds: R <= %d or R >= %d\n", res.CriticalLower, res.CriticalUpper)
	// Output:
	// mid-p=0.0476 alpha=0.05 reject=false
	// bounds: R <= 2 or R >= 10
}

// With 4 values of each kind no arrangement is significant at α = 0.05: both critical
// bounds are sentinels outside the possible run counts.
func ExampleResult_Summary() {
	res, _ := wwruns.Test(wwruns.Counts{N1: 4, N2: 4, Runs: 8}) // x o x o x o x o
	fmt.Print(res.Summary())
	// Output:
	// Wald–Wolfowitz Runs Test (two-sided)
	// In plain words: With N1 = 4, N2 = 4, there are too few values of one or both kinds for this test to detect anything at this α (p = 0.0571, α = 0.05).
	//
	// H0: every ordering of these n1 and n2 values is equally likely
	// Ha: some orderings are more likely (too few or too many runs)
	//
	// Counts: n1 = 4, n2 = 4, N = 8
	// Observed runs: R = 8
	// Expected E[R] = 5.0000
	// Variance Var[R] = 1.714286
	//
	// Method: exact via combinatorics
	// Significance level: α = 0.05
	// Critical region (two-sided): Reject H0 if R ≤ 1 or R ≥ 10
	// (A bound of 1 or N+2 lies outside the possible run counts: that tail can never reject.)
	// p-value (two-sided): 0.0571429
	// Decision: Fail to reject H0 at α = 0.05.
}

// Coin flips: the test looks at the ORDER of heads and tails, not at how many there are of each.
// A coin that lands heads 80% of the time, but in a well-mixed order, is not flagged.
func ExampleTest_coinFlips() {
	// 200 flips of a coin that lands heads about 80% of the time, in a well-mixed order.
	flips := strings.Split(
		"HTHTTHHHTHHTHHHHHHHHHHHHHHHHHHHHHHHTHHHHHHHHHHHHHH"+
			"HTHHHHHTHHHHHHHHHHHHTHHHTHHTHTHHHHHHHHHHHHTHTTTHHH"+
			"THHTHHHHHHHHHHHTHHHHHHHHHTHHTHTHHHHTHHTTHTHHHHTHHH"+
			"HHHHTHHHHHHHHTTHHHHHTTHHHHHHHHHHHHHHHHHHTHHHHHHHHH", "")

	heads, err := wwruns.CountLabels(flips, "H", "T")
	if err != nil {
		fmt.Println("error:", err)
		return
	}
	res, err := wwruns.Test(heads)
	if err != nil {
		fmt.Println("error:", err)
		return
	}
	fmt.Printf("heads=%d tails=%d runs=%d reject=%v\n", res.N1, res.N2, res.Runs, res.Reject)
	// To check the mix itself (is 80% heads plausible for a fair coin?), use a binomial or proportion
	// test; that is outside this library.
	fmt.Println(res.Interpretation())
	// Output:
	// heads=167 tails=33 runs=55 reject=false
	// Not enough evidence of clustering or alternation (p = 0.889, α = 0.05). This does not show that the order is random; the test only looks at the order of the two kinds of value, not at how many there are of each.
}

// A request log in time order: did the 8 failures among 30 requests come in a burst?
func ExampleResult_Interpretation() {
	requests := strings.Split("ok ok ok ok ok ok ok ok failed failed failed failed failed failed ok ok "+
		"ok ok ok failed ok ok ok ok failed ok ok ok ok ok", " ")

	failed, err := wwruns.CountLabels(requests, "failed", "ok")
	if err != nil {
		fmt.Println("error:", err)
		return
	}
	res, err := wwruns.Test(failed)
	if err != nil {
		fmt.Println("error:", err)
		return
	}
	clustering, alternation := res.CanDetect()
	fmt.Printf("failed=%d ok=%d runs=%d\n", res.N1, res.N2, res.Runs)
	fmt.Printf("can detect clustering=%v alternation=%v\n", clustering, alternation)
	fmt.Printf("reject=%v (%v runs)\n", res.Reject, res.Why)
	fmt.Println(res.Interpretation())
	// The same 8 failures spread out: nothing detected, and with only 8 failures the test could never
	// flag alternation, which Interpretation says explicitly.
	spread := strings.Split("ok ok failed ok ok ok failed ok ok ok ok failed ok ok ok failed ok ok "+
		"failed ok ok ok ok failed ok ok failed ok ok failed", " ")
	failed, err = wwruns.CountLabels(spread, "failed", "ok")
	if err != nil {
		fmt.Println("error:", err)
		return
	}
	res, err = wwruns.Test(failed)
	if err != nil {
		fmt.Println("error:", err)
		return
	}
	fmt.Printf("runs=%d reject=%v\n", res.Runs, res.Reject)
	fmt.Println(res.Interpretation())
	// Output:
	// failed=8 ok=22 runs=7
	// can detect clustering=true alternation=false
	// reject=true (too few runs)
	// The two kinds of value are more clustered than would be expected if every ordering were equally likely (too few runs; p = 0.0158, α = 0.05). Possible causes: bursts, a trend or level shift, values that persist from one step to the next, or data sorted or grouped before testing; this test does not tell which.
	// runs=16 reject=false
	// Not enough evidence of clustering (p = 0.149, α = 0.05). With N1 = 8, N2 = 22, no ordering of these values would count as alternation at this α, so this result says nothing about alternation.
}

// Measurements that drift upward: coded above/below their median, high and low values come in
// stretches.
func ExampleCountAboveBelowMedian() {
	readings := []int{10, 12, 11, 13, 12, 14, 15, 14, 16, 17, 16, 18, 19, 18, 20, 21, 20, 22, 23, 22, 24, 25}
	xs := make([]float64, len(readings))
	for i, v := range readings {
		xs[i] = float64(v)
	}

	c, median, err := wwruns.CountAboveBelowMedian(xs)
	if err != nil {
		fmt.Println("error:", err)
		return
	}
	res, err := wwruns.Test(c)
	if err != nil {
		fmt.Println("error:", err)
		return
	}
	fmt.Printf("median=%g kept=%d above=%d below=%d runs=%d\n", median, res.N, res.N1, res.N2, res.Runs)
	fmt.Println(res.Interpretation())
	// Output:
	// median=17.5 kept=22 above=11 below=11 runs=2
	// The two kinds of value are more clustered than would be expected if every ordering were equally likely (too few runs; p = 5.67e-06, α = 0.05). Possible causes: bursts, a trend or level shift, values that persist from one step to the next, or data sorted or grouped before testing; this test does not tell which.
}

// Two machines that strictly take turns produce too many runs.
func ExampleTest_alternating() {
	machine, err := wwruns.CountLabels(strings.Split(strings.Repeat("AB", 12), ""), "A", "B")
	if err != nil {
		fmt.Println("error:", err)
		return
	}
	res, err := wwruns.Test(machine)
	if err != nil {
		fmt.Println("error:", err)
		return
	}
	fmt.Printf("runs=%d reject=%v (%v runs)\n", res.Runs, res.Reject, res.Why)
	fmt.Println(res.Interpretation())
	// Output:
	// runs=24 reject=true (too many runs)
	// The two kinds of value alternate more than would be expected if every ordering were equally likely (too many runs; p = 1.48e-06, α = 0.05). Possible causes: systematic switching (for example round-robin or alternating machines) or over-correction.
}
