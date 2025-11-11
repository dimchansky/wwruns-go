package wwruns

import (
	"fmt"
	"math/rand/v2"
	"testing"
)

// benchSink keeps benchmark results alive so the compiler cannot drop the work.
var benchSink Result

// benchRuns benchmarks runSeq(seq, opts...). It runs the call once first so a benchmark never
// silently measures an error path.
func benchRuns(b *testing.B, seq []bool, opts ...Option) {
	b.Helper()
	c := countBools(seq)
	if _, err := Test(c, opts...); err != nil {
		b.Fatal(err)
	}
	b.ReportAllocs()
	for b.Loop() {
		benchSink, _ = Test(c, opts...)
	}
}

// shuffledBools returns n1 trues and n2 falses in a fixed pseudo-random order. The exact method's cost
// depends only on (n1, n2), not on the arrangement; the fixed seed keeps runs comparable.
func shuffledBools(n1, n2 int) []bool {
	b := make([]bool, n1+n2)
	for i := range n1 {
		b[i] = true
	}
	r := rand.New(rand.NewPCG(1, 2))
	r.Shuffle(len(b), func(i, j int) { b[i], b[j] = b[j], b[i] })
	return b
}

// BenchmarkExactDefault is the most common call: a small sample on the default exact path.
func BenchmarkExactDefault(b *testing.B) {
	benchRuns(b, shuffledBools(10, 10))
}

// BenchmarkExactUnbalanced is a rare-event series: 10 events in 100 000 observations takes the
// default exact path, with most of the time spent on the input.
func BenchmarkExactUnbalanced(b *testing.B) {
	benchRuns(b, shuffledBools(10, 100_000))
}

// BenchmarkForcedExact measures the exact method on large samples; all cases are also the default
// path (N ≤ 10 000).
func BenchmarkForcedExact(b *testing.B) {
	for _, c := range [][2]int{{100, 100}, {500, 500}, {2000, 2000}, {100, 3900}} {
		b.Run(fmt.Sprintf("n1=%d_n2=%d", c[0], c[1]), func(b *testing.B) {
			benchRuns(b, shuffledBools(c[0], c[1]), WithMethod(MethodExact))
		})
	}
}

// BenchmarkNormal measures the normal path on []bool input (forced, so N = 1000 also uses it).
func BenchmarkNormal(b *testing.B) {
	for _, n := range []int{1_000, 100_000, 1_000_000} {
		b.Run(fmt.Sprintf("N=%d", n), func(b *testing.B) {
			benchRuns(b, shuffledBools(n/2, n-n/2), WithMethod(MethodNormal))
		})
	}
}

// BenchmarkDefaultLimits measures the default exact method at the corners of the integer-path limits
// (5000/5000 and a smaller count of 2000 in a long series, the most expensive integer cases) and on the
// floating-point path beyond them.
func BenchmarkDefaultLimits(b *testing.B) {
	for _, c := range [][2]int{{5000, 5000}, {2000, 98_000}, {2001, 97_999}, {50_000, 50_000}, {500_000, 500_000}} {
		b.Run(fmt.Sprintf("n1=%d_n2=%d", c[0], c[1]), func(b *testing.B) {
			benchRuns(b, shuffledBools(c[0], c[1]))
		})
	}
}

// BenchmarkInput measures counting 100 000 strings.
func BenchmarkInput(b *testing.B) {
	const n = 100_000
	strs := make([]string, n)
	for i, v := range shuffledBools(n/2, n/2) {
		strs[i] = "heads"
		if !v {
			strs[i] = "tails"
		}
	}
	var sink Counts
	b.Run("CountLabels", func(b *testing.B) {
		b.ReportAllocs()
		for b.Loop() {
			sink, _ = CountLabels(strs, "heads", "tails")
		}
	})
	b.Run("Counter", func(b *testing.B) {
		b.ReportAllocs()
		for b.Loop() {
			var k Counter
			for _, s := range strs {
				k.Add(s == "heads")
			}
			sink = k.Counts()
		}
	})
	_ = sink
}

// BenchmarkSummary measures report formatting.
func BenchmarkSummary(b *testing.B) {
	res, err := runSeq(shuffledBools(10, 10))
	if err != nil {
		b.Fatal(err)
	}
	b.ReportAllocs()
	var s string
	for b.Loop() {
		s = res.Summary()
	}
	_ = s
}
