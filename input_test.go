package wwruns

import (
	"errors"
	"math"
	"strings"
	"testing"
)

func TestCounter(t *testing.T) {
	t.Parallel()
	var k Counter
	if got := k.Counts(); got != (Counts{}) {
		t.Errorf("zero Counter: %+v", got)
	}
	for _, c := range []struct {
		seq  []bool
		want Counts
	}{
		{[]bool{true}, Counts{1, 0, 1}},
		{[]bool{false, false}, Counts{0, 2, 1}},
		{[]bool{true, true, false, true}, Counts{3, 1, 3}},
		{[]bool{false, true, false, true}, Counts{2, 2, 4}},
	} {
		if got := countBools(c.seq); got != c.want {
			t.Errorf("%v: %+v, want %+v", c.seq, got, c.want)
		}
	}
	// Counter agrees with the reference sequence builder for every possible run count.
	for n1 := 1; n1 <= 8; n1++ {
		for n2 := 1; n2 <= 8; n2++ {
			rMin, rMax := runsSupport(n1, n2)
			for r := rMin; r <= rMax; r++ {
				if got := countBools(mustSeq(t, n1, n2, r)); got != (Counts{n1, n2, r}) {
					t.Fatalf("(%d,%d,%d): %+v", n1, n2, r, got)
				}
			}
		}
	}
}

func TestCountsValidation(t *testing.T) {
	t.Parallel()
	for _, c := range []Counts{
		{},
		{-1, 2, 2},
		{2, -1, 2},
		{3, 0, 2},
		{0, 3, 0},
		{2, 2, 1},
		{2, 2, 5},
		{3, 5, 8},
		{maxN, 1, 2},
		{math.MaxInt, math.MaxInt, 2},
		{math.MaxInt, 1, 2},
	} {
		if _, err := Test(c); !errors.Is(err, ErrInvalidCounts) {
			t.Errorf("%+v: %v, want ErrInvalidCounts", c, err)
		}
	}
	for _, c := range []Counts{{1, 0, 1}, {0, 5, 1}, {2, 2, 2}, {2, 2, 4}, {3, 5, 7}, {maxN - 1, 1, 2}} {
		if _, err := Test(c); err != nil {
			t.Errorf("%+v: %v", c, err)
		}
	}
}

func TestCountLabels(t *testing.T) {
	t.Parallel()
	got, err := CountLabels([]string{"ok", "failed", "failed", "ok"}, "failed", "ok")
	if err != nil || got != (Counts{2, 2, 3}) {
		t.Errorf("strings: %+v, %v", got, err)
	}
	// Untyped constants take the element type, so this is checked at compile time.
	if got, err := CountLabels([]int64{1, 0, 1}, 1, 0); err != nil || got != (Counts{2, 1, 3}) {
		t.Errorf("int64: %+v, %v", got, err)
	}
	if got, err := CountLabels([]bool{false, true, true}, true, false); err != nil || got != (Counts{2, 1, 2}) {
		t.Errorf("bool: %+v, %v", got, err)
	}
	// +0 and −0 are the same value under ==.
	if got, err := CountLabels([]float64{0, math.Copysign(0, -1), 1}, 0, 1); err != nil || got != (Counts{2, 1, 2}) {
		t.Errorf("±0: %+v, %v", got, err)
	}
	// Interface element types compare dynamic type and value: int64(1) is not 1.
	if _, err := CountLabels([]any{1, int64(1)}, any(1), any(2)); err == nil || !strings.Contains(err.Error(), "index 1") {
		t.Errorf("[]any mixed types: %v", err)
	}
	// Pointers compare by address, not by pointee.
	one, otherOne := 1, 1
	if _, err := CountLabels([]*int{&one, &otherOne}, &one, nil); err == nil || !strings.Contains(err.Error(), "index 1") {
		t.Errorf("pointers: %v", err)
	}
	if got, err := CountLabels([]string{}, "a", "b"); err != nil || got != (Counts{}) {
		t.Errorf("empty: %+v, %v", got, err)
	}
	// A nil interface value is a valid label; named element types work as is.
	if got, err := CountLabels([]any{nil, 1, nil}, nil, any(1)); err != nil || got != (Counts{2, 1, 3}) {
		t.Errorf("nil label: %+v, %v", got, err)
	}
	type flag bool
	if got, err := CountLabels([]flag{false, true}, true, false); err != nil || got != (Counts{1, 1, 2}) {
		t.Errorf("named bool: %+v, %v", got, err)
	}
	// Labels that can never match are reported as such, even for empty input.
	type S struct{ x any }
	for name, call := range map[string]func() error{
		"NaN label":          func() error { _, err := CountLabels([]float64{}, math.NaN(), 1); return err },
		"NaN both":           func() error { _, err := CountLabels([]float64{1}, math.NaN(), math.NaN()); return err },
		"incomparable label": func() error { _, err := CountLabels([]S{{1}}, S{[]int{1}}, S{2}); return err },
	} {
		if err := call(); err == nil || !strings.Contains(err.Error(), "can never match") {
			t.Errorf("%s: %v, want a can-never-match error", name, err)
		}
	}
	for name, call := range map[string]func() error{
		"unknown value":       func() error { _, err := CountLabels([]string{"a", "b", "c"}, "a", "b"); return err },
		"equal labels":        func() error { _, err := CountLabels([]string{"a"}, "a", "a"); return err },
		"NaN element":         func() error { _, err := CountLabels([]float64{math.NaN()}, 0, 1); return err },
		"incomparable in any": func() error { _, err := CountLabels([]any{"x", []int{1}}, any(2), any("x")); return err },
	} {
		if err := call(); err == nil {
			t.Errorf("%s: want error", name)
		}
	}
	_, err = CountLabels([]string{"ok", "maybe"}, "failed", "ok")
	if err == nil || !strings.Contains(err.Error(), "maybe") || !strings.Contains(err.Error(), "index 1") {
		t.Errorf("error should name value and index: %v", err)
	}
}

func TestCountAboveBelow(t *testing.T) {
	t.Parallel()
	got, err := CountAboveBelow([]float64{1, 5, 3, 3, math.Inf(1), math.Inf(-1)}, 3)
	if err != nil || got != (Counts{2, 2, 3}) { // F T [3 3 skipped] T F
		t.Errorf("CountAboveBelow = %+v, %v", got, err)
	}
	for name, call := range map[string]func() error{
		"NaN threshold": func() error { _, err := CountAboveBelow([]float64{1, 2}, math.NaN()); return err },
		"NaN value":     func() error { _, err := CountAboveBelow([]float64{1, math.NaN()}, 0); return err },
		"all equal":     func() error { _, err := CountAboveBelow([]float64{2, 2}, 2); return err },
		"empty":         func() error { _, err := CountAboveBelow(nil, 0); return err },
	} {
		if err := call(); err == nil {
			t.Errorf("%s: want error", name)
		}
	}
}

func TestCountAboveBelowMedian(t *testing.T) {
	t.Parallel()
	// Odd length: the median value itself is skipped. 5 1 [3] 4 2 → T F T F.
	c, med, err := CountAboveBelowMedian([]float64{5, 1, 3, 4, 2})
	if err != nil || med != 3 || c != (Counts{2, 2, 4}) {
		t.Errorf("odd: %+v, %v, %v", c, med, err)
	}
	// Even length with distinct middle values: nothing is skipped.
	c, med, err = CountAboveBelowMedian([]float64{4, 1, 3, 2})
	if err != nil || med != 2.5 || c != (Counts{2, 2, 4}) {
		t.Errorf("even: %+v, %v, %v", c, med, err)
	}
	// Ties at the median are skipped.
	c, med, err = CountAboveBelowMedian([]float64{1, 2, 2, 2, 3})
	if err != nil || med != 2 || c != (Counts{1, 1, 2}) {
		t.Errorf("ties: %+v, %v, %v", c, med, err)
	}
	if _, med, err = CountAboveBelowMedian([]float64{math.Inf(-1), 0, math.Inf(1)}); err != nil || med != 0 {
		t.Errorf("inf: %v, %v", med, err)
	}
	for name, xs := range map[string][]float64{
		"empty":            nil,
		"NaN":              {1, math.NaN(), 2},
		"undefined median": {math.Inf(-1), math.Inf(1)},
		"all equal":        {7, 7, 7},
	} {
		if _, _, err := CountAboveBelowMedian(xs); err == nil {
			t.Errorf("%s: want error", name)
		}
	}
}

func TestOptionErrors(t *testing.T) {
	t.Parallel()
	c := Counts{1, 1, 2}
	for _, m := range []Method{MethodUnknown, MethodDegenerate, Method(42)} {
		if _, err := Test(c, WithMethod(m)); err == nil || errors.Is(err, ErrInvalidCounts) {
			t.Errorf("WithMethod(%v): %v, want an option error", m, err)
		}
	}
	// The zero Result does not claim that a method ran.
	if var0 := (Result{}); var0.Method != MethodUnknown || var0.Method.String() != "unknown" {
		t.Errorf("zero Result: Method = %v", var0.Method)
	}
	// nil options are skipped.
	if _, err := Test(c, nil, WithAlpha(0.1)); err != nil {
		t.Errorf("nil option: %v", err)
	}
}

// TestHugeCounts checks the policy for counts far beyond what fits in memory: validation up to 2^53,
// the exact default up to σ = sigmaMax, the normal approximation beyond, and the cost guard of forced
// exact integers.
func TestHugeCounts(t *testing.T) {
	t.Parallel()
	// A rare kind in a practically unbounded series: still exact (and decided by the double-double path).
	res, err := Test(Counts{N1: 2001, N2: 1e15, Runs: 4001})
	if err != nil || res.Method != MethodExact || !res.Reject || res.Why != ReasonTooFew {
		t.Errorf("(2001, 1e15): %+v, %v", res, err)
	}
	// σ just above sigmaMax: normal approximation, instantly.
	big := Counts{N1: 3e10, N2: 3e10, Runs: 3e10}
	if _, Var := computeExpectedAndVariance(big.N1, big.N2, big.N1+big.N2); math.Sqrt(Var) <= sigmaMax {
		t.Fatalf("test case σ = %v not above sigmaMax", math.Sqrt(Var))
	}
	if res, err := Test(big); err != nil || res.Method != MethodNormal || math.IsNaN(res.Z) {
		t.Errorf("σ > sigmaMax: %+v, %v", res, err)
	}
	if res, err := Test(Counts{N1: maxN / 2, N2: maxN / 2, Runs: maxN / 2}); err != nil || res.Method != MethodNormal {
		t.Errorf("N = 2^53: %+v, %v", res, err)
	}
	// Forced exact beyond the integer budget refuses instead of running for hours.
	if _, err := Test(Counts{N1: 5e8, N2: 5e8, Runs: 5e8}, WithMethod(MethodExact)); !errors.Is(err, ErrTooExpensive) {
		t.Errorf("forced exact at 5e8/5e8: %v, want ErrTooExpensive", err)
	}
	// α below the float path's range at a size where integers are too expensive: a clear error.
	if _, err := Test(Counts{N1: 5e6, N2: 5e6, Runs: 5e6 + 1}, WithAlpha(1e-201)); !errors.Is(err, ErrTooExpensive) || !strings.Contains(err.Error(), "below") {
		t.Errorf("tiny α at 5e6/5e6: %v, want the α-below error", err)
	}
}

func TestResultString(t *testing.T) {
	t.Parallel()
	for c, want := range map[Counts]string{
		{8, 22, 7}:   "exact: N1=8 N2=22 runs=7 p=0.0158 α=0.05: reject (too few runs)",
		{10, 10, 11}: "exact: N1=10 N2=10 runs=11 p=1 α=0.05: fail to reject",
		{3, 0, 1}:    "degenerate: N1=3 N2=0 runs=1 p=1 α=0.05: not applicable (one kind of value)",
	} {
		res, err := Test(c)
		if err != nil {
			t.Fatal(err)
		}
		if got := res.String(); got != want || strings.Contains(got, "\n") {
			t.Errorf("%+v: String() = %q, want %q", c, got, want)
		}
	}
}
