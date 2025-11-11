package wwruns

import (
	"math"
	"strings"
	"testing"
)

func TestCanDetect(t *testing.T) {
	t.Parallel()
	normal := WithMethod(MethodNormal)
	cases := []struct {
		name                string
		n1, n2              int
		opts                []Option
		clustering, alterna bool
		method              Method
	}{
		{"exact 4/4: nothing detectable", 4, 4, nil, false, false, MethodExact},
		{"exact 8/22: no alternation", 8, 22, nil, true, false, MethodExact},
		{"exact 22/8: symmetric", 22, 8, nil, true, false, MethodExact},
		{"exact 10/10: both", 10, 10, nil, true, true, MethodExact},
		{"exact 50/50: both", 50, 50, nil, true, true, MethodExact},
		{"exact 11/600: no alternation", 11, 600, nil, true, false, MethodExact},
		{"normal 50/50: both", 50, 50, []Option{normal}, true, true, MethodNormal},
		{"normal 11/600: no alternation", 11, 600, []Option{normal}, true, false, MethodNormal},
		{
			"normal 11/600 uncorrected: no alternation", 11, 600,
			[]Option{normal, WithContinuityCorrection(false)},
			true, false, MethodNormal,
		},
		{"default exact (float) 2500/8000: both", 2500, 8000, nil, true, true, MethodExact},
		{"forced normal 2500/8000: both", 2500, 8000, []Option{normal}, true, true, MethodNormal},
		{"default exact 2000/8001: both", 2000, 8001, nil, true, true, MethodExact},
	}
	for _, c := range cases {
		res, err := runSeq(mustSeq(t, c.n1, c.n2, 2), c.opts...)
		if err != nil {
			t.Fatal(err)
		}
		cl, al := res.CanDetect()
		if res.Method != c.method || cl != c.clustering || al != c.alterna {
			t.Errorf("%s: method=%v CanDetect=(%v,%v), want %v (%v,%v)", c.name, res.Method, cl, al, c.method, c.clustering, c.alterna)
		}
	}

	// Mapping of the sentinels to directions: CriticalLower == 1 → no clustering, CriticalUpper == N+2 →
	// no alternation.
	one, five, twelve := 1, 5, 12
	if cl, al := (Result{Method: MethodExact, N: 10, CriticalLower: one, CriticalUpper: five}).CanDetect(); cl || !al {
		t.Errorf("lower sentinel: (%v,%v), want (false,true)", cl, al)
	}
	if cl, al := (Result{Method: MethodExact, N: 10, CriticalLower: five, CriticalUpper: twelve}).CanDetect(); !cl || al {
		t.Errorf("upper sentinel: (%v,%v), want (true,false)", cl, al)
	}
	if cl, al := (Result{Method: MethodDegenerate}).CanDetect(); cl || al {
		t.Errorf("degenerate: (%v,%v), want (false,false)", cl, al)
	}
}

// interpretationCases covers every branch of Interpretation.
func interpretationCases(t *testing.T) map[string]Result {
	t.Helper()
	run := func(seq []bool, opts ...Option) Result {
		res, err := runSeq(seq, opts...)
		if err != nil {
			t.Fatal(err)
		}
		return res
	}
	return map[string]Result{
		"tooFew":        run(mustSeq(t, 10, 10, 2)),
		"tooMany":       run(mustSeq(t, 10, 10, 20)),
		"notRejected":   run(mustSeq(t, 10, 10, 11)),
		"oneDirection":  run(mustSeq(t, 8, 22, 16)),
		"nothing":       run(mustSeq(t, 4, 4, 8)),
		"midP":          run(mustSeq(t, 5, 5, 3), WithMidP(true)),
		"degenerate":    run([]bool{true, true, true}),
		"normalExtreme": run(mustSeq(t, 2000, 2000, 4000), WithMethod(MethodNormal)),
		"alpha007":      run(mustSeq(t, 10, 10, 11), WithAlpha(0.07)),
	}
}

func TestInterpretation(t *testing.T) {
	t.Parallel()
	cs := interpretationCases(t)
	want := map[string][]string{
		"tooFew":        {"more clustered", "too few runs", "α = 0.05", "does not tell which"},
		"tooMany":       {"alternate more", "too many runs", "α = 0.05"},
		"notRejected":   {"Not enough evidence of clustering or alternation", "does not show that the order is random", "not at how many"},
		"oneDirection":  {"Not enough evidence of clustering (p = ", "N1 = 8, N2 = 22", "says nothing about alternation"},
		"nothing":       {"With N1 = 4, N2 = 4", "too few values of one or both kinds", "p = "},
		"midP":          {"Not enough evidence", "mid-p value, for information"},
		"degenerate":    {"Only one kind of value"},
		"normalExtreme": {"too many runs", "p < 1e-300"},
		"alpha007":      {"α = 0.07"},
	}
	for name, res := range cs {
		got := res.Interpretation()
		for _, w := range want[name] {
			if !strings.Contains(got, w) {
				t.Errorf("%s: %q missing %q", name, got, w)
			}
		}
	}
	// Tail precision: at |Z| ≈ 63 the true p is ~1e-870 (below float64), but at |Z| = 9 it is 2.26e-19.
	if p := cs["normalExtreme"].PValue; p != 0 {
		t.Errorf("normalExtreme: PValue = %v, want 0 (true value below float64 range)", p)
	}
	if got := (Result{Method: MethodNormal, PValue: 0, Alpha: 0.05}).Interpretation(); !strings.Contains(got, "p < 1e-300") {
		t.Errorf("p == 0 must print as p < 1e-300: %q", got)
	}
	E, Var := computeExpectedAndVariance(100, 100, 200)
	r := int(math.Round(E + 9*math.Sqrt(Var) + 0.5)) // |Z| ≈ 9 with the correction
	res := computeNormalApproximation(100, 100, 200, r, E, Var, 0.05, true)
	if want := math.Erfc(math.Abs(res.Z) / math.Sqrt2); res.PValue == 0 || math.Abs(res.PValue-want) > 1e-12*want {
		t.Errorf("|Z| = %.3f: PValue = %g, want %g (no loss of precision in the tail)", res.Z, res.PValue, want)
	}
}

// TestInterpretationForbiddenPhrases guards against wording that misleads non-statisticians.
func TestInterpretationForbiddenPhrases(t *testing.T) {
	t.Parallel()
	forbidden := []string{
		"is random", "are random", "passed", "probability that", "proves", "confirms",
		"no evidence", "p = 0 ", "p = 0,", "p = 0)",
	}
	texts := []string{}
	for _, res := range interpretationCases(t) {
		texts = append(texts, res.Interpretation(), res.Summary())
	}
	for n1 := 1; n1 <= 12; n1++ {
		for n2 := 1; n2 <= 12; n2++ {
			rMin, rMax := runsSupport(n1, n2)
			for r := rMin; r <= rMax; r++ {
				res, err := runSeq(mustSeq(t, n1, n2, r))
				if err != nil {
					t.Fatal(err)
				}
				texts = append(texts, res.Interpretation())
			}
		}
	}
	for _, s := range texts {
		// The negated "does not show that the order is random" is the one allowed use of "random".
		low := strings.ReplaceAll(strings.ToLower(s), "does not show that the order is random", "")
		for _, f := range forbidden {
			if strings.Contains(low, f) {
				t.Errorf("forbidden phrase %q in %q", f, s)
			}
		}
	}
}

func TestErrorMessagesSuggestRemedy(t *testing.T) {
	t.Parallel()
	_, err := CountLabels([]int{1, 0, 3}, 1, 0)
	if err == nil || !strings.Contains(err.Error(), "index 2") || !strings.Contains(err.Error(), "3") {
		t.Errorf("unknown value: %v", err)
	}
	_, err = runSeq(mustSeq(t, 5, 20, 3), WithMethod(MethodNormal))
	if err == nil || !strings.Contains(err.Error(), "MethodExact") {
		t.Errorf("forced normal: %v", err)
	}
}
