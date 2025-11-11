package wwruns

// Validation of the library's numbers against the independent references in reference_test.go
// and against the published NIST/SEMATECH e-Handbook example.

import (
	"fmt"
	"math"
	"math/big"
	"sort"
	"strconv"
	"strings"
	"testing"
)

// testAlphas are the significance levels checked exactly, as decimal rationals.
var testAlphas = []struct {
	f float64
	r *big.Rat
}{
	{0.01, big.NewRat(1, 100)},
	{0.05, big.NewRat(1, 20)},
	{0.10, big.NewRat(1, 10)},
}

// TestReferencesAgree cross-checks the two independent references (brute force vs DP).
func TestReferencesAgree(t *testing.T) {
	t.Parallel()
	for N := 1; N <= bruteMaxN; N++ {
		for n1 := 0; n1 <= N; n1++ {
			n2 := N - n1
			brute, dp := bruteCounts(n1, n2), dpCounts(n1, n2)
			for r := 0; r <= N; r++ {
				if dp[r].Cmp(big.NewInt(brute[r])) != 0 {
					t.Fatalf("n1=%d n2=%d r=%d: brute=%d dp=%s", n1, n2, r, brute[r], dp[r])
				}
			}
		}
	}
}

// TestRunsPMFRatMatchesReference checks the closed-form PMF and its support exactly.
func TestRunsPMFRatMatchesReference(t *testing.T) {
	t.Parallel()
	for n1 := 1; n1 <= dpMaxN; n1++ {
		for n2 := 1; n2 <= dpMaxN; n2++ {
			ref := refPMF(n1, n2)
			got := runsPMFRat(n1, n2)
			rMin, rMax := runsSupport(n1, n2)
			if len(got) != rMax-rMin+1 {
				t.Fatalf("n1=%d n2=%d: runsPMFRat has %d entries, want %d", n1, n2, len(got), rMax-rMin+1)
			}
			for r, want := range ref {
				inSupport := r >= rMin && r <= rMax
				if (want.Sign() > 0) != inSupport {
					t.Fatalf("n1=%d n2=%d r=%d: support [%d,%d] disagrees with reference P=%s",
						n1, n2, r, rMin, rMax, want.RatString())
				}
				if inSupport && got[r].Cmp(want) != 0 {
					t.Fatalf("n1=%d n2=%d r=%d: runsPMFRat=%s, reference=%s",
						n1, n2, r, got[r].RatString(), want.RatString())
				}
			}
		}
	}
}

// TestMomentsMatchReference checks E[R] and Var[R] against the exact moments of the reference PMF.
func TestMomentsMatchReference(t *testing.T) {
	t.Parallel()
	for n1 := 1; n1 <= dpMaxN; n1++ {
		for n2 := 1; n2 <= dpMaxN; n2++ {
			E, Var := computeExpectedAndVariance(n1, n2, n1+n2)
			rE, rVar := refMoments(refPMF(n1, n2))
			wantE, _ := rE.Float64()
			wantVar, _ := rVar.Float64()
			if relErr(E, wantE) > 1e-12 || math.Abs(Var-wantVar) > 1e-12*math.Max(1, wantVar) {
				t.Fatalf("n1=%d n2=%d: E=%v Var=%v, reference E=%v Var=%v", n1, n2, E, Var, wantE, wantVar)
			}
		}
	}
}

// TestExactMethodEndToEnd runs Test on the counts of a sequence for every attainable (n1, n2, R) with N ≤ 20
// and compares PValue (with and without mid-p), the critical bounds, Reject and Why with the
// reference computed from the definitions.
func TestExactMethodEndToEnd(t *testing.T) {
	t.Parallel()
	for N := 2; N <= bruteMaxN; N++ {
		for n1 := 1; n1 < N; n1++ {
			n2 := N - n1
			d := newRefDist(n1, n2)
			for r := range d.pmf {
				if d.pmf[r].Sign() == 0 {
					continue
				}
				seq, ok := seqWithRuns(n1, n2, r)
				if !ok {
					t.Fatalf("n1=%d n2=%d r=%d: cannot build sequence for attainable r", n1, n2, r)
				}
				for _, a := range testAlphas {
					checkExactCase(t, seq, n1, n2, r, d, a.f, a.r)
				}
			}
		}
	}
}

func checkExactCase(t *testing.T, seq []bool, n1, n2, r int, d refDist, alpha float64, alphaRat *big.Rat) {
	t.Helper()
	name := fmt.Sprintf("n1=%d n2=%d r=%d alpha=%v", n1, n2, r, alpha)
	plain, err := runSeq(seq, WithMethod(MethodExact), WithAlpha(alpha))
	if err != nil {
		t.Fatalf("%s: %v", name, err)
	}
	mid, err := runSeq(seq, WithMethod(MethodExact), WithAlpha(alpha), WithMidP(true))
	if err != nil {
		t.Fatalf("%s midP: %v", name, err)
	}
	if plain.N1 != n1 || plain.N2 != n2 || plain.Runs != r || plain.Method != MethodExact {
		t.Fatalf("%s: got N1=%d N2=%d Runs=%d Method=%v", name, plain.N1, plain.N2, plain.Runs, plain.Method)
	}

	wantP := d.pValue(r, false)
	wantPf, _ := wantP.Float64()
	wantMid, _ := d.pValue(r, true).Float64()
	if math.Abs(plain.PValue-wantPf) > 1e-12 {
		t.Errorf("%s: PValue=%.15g, reference %.15g", name, plain.PValue, wantPf)
	}
	if math.Abs(mid.PValue-wantMid) > 1e-12 {
		t.Errorf("%s: mid-p PValue=%.15g, reference %.15g", name, mid.PValue, wantMid)
	}

	L, U := d.bounds(alphaRat)
	if plain.CriticalLower != L || plain.CriticalUpper != U {
		t.Errorf("%s: bounds (%d,%d), reference (%d,%d)", name, plain.CriticalLower, plain.CriticalUpper, L, U)
	}

	wantWhy := ReasonNone
	switch {
	case r <= L:
		wantWhy = ReasonTooFew
	case r >= U:
		wantWhy = ReasonTooMany
	}
	if plain.Reject != (wantWhy != ReasonNone) || plain.Why != wantWhy {
		t.Errorf("%s: Reject=%v Why=%v, want Why=%v", name, plain.Reject, plain.Why, wantWhy)
	}
	// Without mid-p the bound rule and the p-value rule are the same test.
	if refReject := wantP.Cmp(alphaRat) <= 0; plain.Reject != refReject {
		t.Errorf("%s: Reject=%v but exact p ≤ alpha is %v", name, plain.Reject, refReject)
	}
	// Mid-p changes only the reported p-value, never the decision.
	if mid.Reject != plain.Reject || mid.Why != plain.Why ||
		mid.CriticalLower != L || mid.CriticalUpper != U {
		t.Errorf("%s: mid-p changed the decision or bounds", name)
	}
}

// TestCriticalBoundsGridReference checks the bounds for n1, n2 in 1..dpMaxN at three alphas.
func TestCriticalBoundsGridReference(t *testing.T) {
	t.Parallel()
	for n1 := 1; n1 <= dpMaxN; n1++ {
		for n2 := 1; n2 <= dpMaxN; n2++ {
			ref := newRefDist(n1, n2)
			for _, a := range testAlphas {
				L, U := criticalBounds(n1, n2, a.f)
				wL, wU := ref.bounds(a.r)
				if L != wL || U != wU {
					t.Fatalf("n1=%d n2=%d alpha=%v: bounds (%d,%d), reference (%d,%d)", n1, n2, a.f, L, U, wL, wU)
				}
			}
		}
	}
}

// TestCriticalBoundsExactTie pins a case where a tail equals alpha/2 exactly: for (3,14),
// P(R ≤ 3) = 1/40, so L = 3 at alpha = 0.05 only if alpha is converted to exactly 1/20.
func TestCriticalBoundsExactTie(t *testing.T) {
	t.Parallel()
	le := newRefDist(3, 14).le[3]
	if le.Cmp(big.NewRat(1, 40)) != 0 {
		t.Fatalf("P(R ≤ 3) = %s, want 1/40", le.RatString())
	}
	L, _ := criticalBounds(3, 14, 0.05)
	if L != 3 {
		t.Errorf("L = %d, want 3", L)
	}
}

// TestForcedExactLargeSample checks forced exact at (40,40) against the DP reference.
func TestForcedExactLargeSample(t *testing.T) {
	t.Parallel()
	d := newRefDist(40, 40)
	for _, r := range []int{25, 41, 57} {
		seq := mustSeq(t, 40, 40, r)
		res, err := runSeq(seq, WithMethod(MethodExact))
		if err != nil {
			t.Fatal(err)
		}
		want, _ := d.pValue(r, false).Float64()
		if relErr(res.PValue, want) > 1e-12 {
			t.Errorf("r=%d: PValue=%.15g, reference %.15g", r, res.PValue, want)
		}
		wL, wU := d.bounds(big.NewRat(1, 20))
		if res.CriticalLower != wL || res.CriticalUpper != wU {
			t.Errorf("r=%d: bounds (%d,%d), reference (%d,%d)", r, res.CriticalLower, res.CriticalUpper, wL, wU)
		}
	}
}

// TestNormalApproximationAccuracy compares the forced (continuity-corrected) normal p-value with
// the exact p-value over n1, n2 in 11..40. The tolerances are regression guards set from measurement
// (worst balanced relative error ≈ 0.18, worst absolute error ≈ 0.047), not accuracy promises.
func TestNormalApproximationAccuracy(t *testing.T) {
	t.Parallel()
	const relBalanced, absAll = 0.25, 0.06
	for n1 := 11; n1 <= dpMaxN; n1++ {
		for n2 := 11; n2 <= dpMaxN; n2++ {
			d := newRefDist(n1, n2)
			for r := range d.pmf {
				if d.pmf[r].Sign() == 0 {
					continue
				}
				exact, _ := d.pValue(r, false).Float64()
				if exact < 0.001 || exact > 0.2 {
					continue
				}
				seq := mustSeq(t, n1, n2, r)
				res, err := runSeq(seq, WithMethod(MethodNormal))
				if err != nil || res.Method != MethodNormal {
					t.Fatalf("n1=%d n2=%d r=%d: method %v, err %v", n1, n2, r, res.Method, err)
				}
				if d := math.Abs(res.PValue - exact); d > absAll {
					t.Errorf("n1=%d n2=%d r=%d: normal p %.4g vs exact %.4g (abs err %.3g)", n1, n2, r, res.PValue, exact, d)
				}
				balanced := n1-n2 <= 3 && n2-n1 <= 3
				if balanced && exact >= 0.01 && relErr(res.PValue, exact) > relBalanced {
					t.Errorf("n1=%d n2=%d r=%d: normal p %.4g vs exact %.4g (rel err %.3g)",
						n1, n2, r, res.PValue, exact, relErr(res.PValue, exact))
				}
			}
		}
	}
}

// TestNormalGoldenValues pins Z and p for a few cases. Expected values were computed outside
// the library (Python math.erfc) from Z = sign(d)·max(|d|−0.5, 0)/σ (corrected) or Z = d/σ,
// with d = R − E[R].
func TestNormalGoldenValues(t *testing.T) {
	t.Parallel()
	cases := []struct {
		n1, n2, r int
		cc        bool
		z, p      float64
	}{
		{20, 20, 14, true, -2.0823506454308593, 0.037310453037358984},
		{20, 20, 14, false, -2.242531464310156, 0.024927044113953464},
		{15, 21, 25, true, 2.088931871468374, 0.03671385636270413},
		{30, 12, 10, true, -2.941818438094687, 0.0032629117300789273},
		{30, 12, 10, false, -3.134273849932657, 0.0017227999316480214},
		{11, 12, 20, true, 3.0031248133463677, 0.0026722281289588493},
	}
	for _, c := range cases {
		seq, ok := seqWithRuns(c.n1, c.n2, c.r)
		if !ok {
			t.Fatalf("cannot build (%d,%d,%d)", c.n1, c.n2, c.r)
		}
		res, err := runSeq(seq, WithMethod(MethodNormal), WithContinuityCorrection(c.cc))
		if err != nil {
			t.Fatal(err)
		}
		if res.Method != MethodNormal || res.ContinuityCorrection != c.cc {
			t.Fatalf("(%d,%d,%d,cc=%v): Method=%v ContinuityCorrection=%v", c.n1, c.n2, c.r, c.cc, res.Method, res.ContinuityCorrection)
		}
		if math.Abs(res.Z-c.z) > 1e-9 || math.Abs(res.PValue-c.p) > 1e-9 {
			t.Errorf("(%d,%d,%d,cc=%v): Z=%.12g p=%.12g, want Z=%.12g p=%.12g", c.n1, c.n2, c.r, c.cc, res.Z, res.PValue, c.z, c.p)
		}
	}
}

// TestNormalSignAndDeadBand checks the direction of Z and that the continuity correction never
// pushes Z past zero: Z = +0 and p = 1 whenever |R − E| ≤ 0.5.
func TestNormalSignAndDeadBand(t *testing.T) {
	t.Parallel()
	cases := []struct {
		name      string
		n1, n2, r int
		wantSign  int // -1, 0, +1
	}{
		{"below_E_within_half", 11, 12, 12, 0},     // E = 12.478
		{"above_E_just_past_half", 11, 12, 13, +1}, // 13 − 12.478 = 0.522
		{"just_below_band", 11, 12, 11, -1},
		{"just_above_band", 11, 12, 14, +1},
		{"E_half_integer_low", 15, 21, 18, 0}, // E = 18.5, |d| = 0.5 exactly
		{"E_half_integer_high", 15, 21, 19, 0},
		{"far_below", 20, 20, 10, -1},
		{"far_above", 20, 20, 32, +1},
	}
	for _, c := range cases {
		seq := mustSeq(t, c.n1, c.n2, c.r)
		res, err := runSeq(seq, WithMethod(MethodNormal))
		if err != nil {
			t.Fatal(err)
		}
		z := res.Z
		switch c.wantSign {
		case 0:
			if z != 0 || math.Signbit(z) || res.PValue != 1 || res.Why != ReasonNone {
				t.Errorf("%s: Z=%v (signbit %v) p=%v Why=%v, want Z=+0 p=1 Why=none", c.name, z, math.Signbit(z), res.PValue, res.Why)
			}
		case -1:
			if !(z < 0) {
				t.Errorf("%s: Z=%v, want negative", c.name, z)
			}
		case +1:
			if !(z > 0) {
				t.Errorf("%s: Z=%v, want positive", c.name, z)
			}
		}
		if res.Reject {
			want := ReasonTooFew
			if z > 0 {
				want = ReasonTooMany
			}
			if res.Why != want {
				t.Errorf("%s: Why=%v, want %v", c.name, res.Why, want)
			}
		}
	}
}

// lewData is LEW.DAT from the NIST/SEMATECH e-Handbook of Statistical Methods: 200 beam deflection
// measurements (H. S. Lew, NBS, 1969), https://itl.nist.gov/div898/handbook/datasets/LEW.DAT
// (the file's 25-line header is omitted).
var lewData = []float64{
	-213, -564, -35, -15, 141, 115, -420, -360, 203, -338, -431, 194, -220, -513, 154, -125, -559, 92, -21, -579,
	-52, 99, -543, -175, 162, -457, -346, 204, -300, -474, 164, -107, -572, -8, 83, -541, -224, 180, -420, -374,
	201, -236, -531, 83, 27, -564, -112, 131, -507, -254, 199, -311, -495, 143, -46, -579, -90, 136, -472, -338,
	202, -287, -477, 169, -124, -568, 17, 48, -568, -135, 162, -430, -422, 172, -74, -577, -13, 92, -534, -243,
	194, -355, -465, 156, -81, -578, -64, 139, -449, -384, 193, -198, -538, 110, -44, -577, -6, 66, -552, -164,
	161, -460, -344, 205, -281, -504, 134, -28, -576, -118, 156, -437, -381, 200, -220, -540, 83, 11, -568, -160,
	172, -414, -408, 188, -125, -572, -32, 139, -492, -321, 205, -262, -504, 142, -83, -574, 0, 48, -571, -106,
	137, -501, -266, 190, -391, -406, 194, -186, -553, 83, -13, -577, -49, 103, -515, -280, 201, 300, -506, 131,
	-45, -578, -80, 138, -462, -361, 201, -211, -554, 32, 74, -533, -235, 187, -372, -442, 182, -147, -566, 25,
	68, -535, -244, 194, -351, -463, 174, -125, -570, 15, 72, -550, -190, 172, -424, -385, 198, -218, -536, 96,
}

// TestNISTHandbookExample reproduces NIST/SEMATECH e-Handbook section 1.3.5.13
// (https://itl.nist.gov/div898/handbook/eda/section3/eda35d.htm): runs above/below the median of
// LEW.DAT, reported as Z = 2.6938 and p = 0.007065 (lawstat runs.test, no continuity correction).
func TestNISTHandbookExample(t *testing.T) {
	t.Parallel()
	if len(lewData) != 200 {
		t.Fatalf("LEW.DAT has %d values, want 200", len(lewData))
	}
	sorted := append([]float64(nil), lewData...)
	sort.Float64s(sorted)
	median := (sorted[99] + sorted[100]) / 2
	kinds, err := CountAboveBelow(lewData, median)
	if err != nil || kinds.N1+kinds.N2 != 200 {
		t.Fatalf("LEW coding: %+v, %v", kinds, err)
	}
	res, err := Test(kinds, WithMethod(MethodNormal), WithContinuityCorrection(false))
	if err != nil {
		t.Fatal(err)
	}
	if res.Method != MethodNormal || res.N1 != 100 || res.N2 != 100 || res.Runs != 120 {
		t.Fatalf("Method=%v N1=%d N2=%d Runs=%d, want normal 100/100/120", res.Method, res.N1, res.N2, res.Runs)
	}
	if res.Expected != 101 || math.Abs(math.Sqrt(res.Variance)-7.0533) > 1e-4 {
		t.Errorf("E=%v sd=%v, want 101 and 7.0533", res.Expected, math.Sqrt(res.Variance))
	}
	if math.Abs(res.Z-2.6938) > 1e-4 || math.Abs(res.PValue-0.007065) > 1e-6 {
		t.Errorf("Z=%.6f p=%.6g, NIST reports Z=2.6938 p=0.007065", res.Z, res.PValue)
	}
	if !res.Reject || res.Why != ReasonTooMany {
		t.Errorf("Reject=%v Why=%v, want reject (too many)", res.Reject, res.Why)
	}
	if s := res.Summary(); !strings.Contains(s, "without continuity correction") {
		t.Errorf("Summary does not state the uncorrected method:\n%s", s)
	}

	// Forced normal with the default correction on the same data.
	cor, err := Test(kinds, WithMethod(MethodNormal))
	if err != nil {
		t.Fatal(err)
	}
	wantZ := (120 - 0.5 - 101) / math.Sqrt(cor.Variance)
	if !cor.ContinuityCorrection || math.Abs(cor.Z-wantZ) > 1e-12 {
		t.Errorf("corrected Z=%v (cc=%v), want %v with correction", cor.Z, cor.ContinuityCorrection, wantZ)
	}

	// Default: N = 200, so the exact method, which also rejects (too many runs).
	def, err := Test(kinds)
	if err != nil {
		t.Fatal(err)
	}
	if def.Method != MethodExact || !math.IsNaN(def.Z) || !def.Reject || def.Why != ReasonTooMany {
		t.Errorf("default: Method=%v Z=%v Reject=%v Why=%v, want exact, NaN Z, reject (too many)", def.Method, def.Z, def.Reject, def.Why)
	}
}

// TestMethodSelectionDefaults checks that the default is always the exact method (integers within
// N ≤ 10 000 or min(n1, n2) ≤ 2000, floating point beyond), with no z statistic.
func TestMethodSelectionDefaults(t *testing.T) {
	t.Parallel()
	cases := []struct {
		n1, n2 int
		want   Method
	}{
		{10, 11, MethodExact},
		{11, 10, MethodExact},
		{10, 10, MethodExact},
		{11, 11, MethodExact},
		{11, 40, MethodExact},
		{5000, 5000, MethodExact},
		{2001, 8000, MethodExact},
		{8000, 2001, MethodExact},
		{2000, 8001, MethodExact},
		{2000, 50_000, MethodExact},
		{2001, 50_000, MethodExact},
		{10, 100_000, MethodExact},
		{20_000, 20_000, MethodExact},
	}
	for _, c := range cases {
		seq := mustSeq(t, c.n1, c.n2, 2)
		res, err := runSeq(seq)
		if err != nil {
			t.Fatal(err)
		}
		if res.Method != c.want || !math.IsNaN(res.Z) {
			t.Errorf("(%d,%d): Method=%v Z=%v, want %v and no Z", c.n1, c.n2, res.Method, res.Z, c.want)
		}
	}
}

// TestAlphaValidation checks that invalid alphas are rejected and that option errors are sticky.
func TestAlphaValidation(t *testing.T) {
	t.Parallel()
	seq := []bool{true, false, true, true, false}
	for _, a := range []float64{0, 1, -0.1, 1.5, 2, math.NaN(), math.Inf(1), math.Inf(-1)} {
		if _, err := runSeq(seq, WithAlpha(a)); err == nil || !strings.Contains(err.Error(), "alpha") {
			t.Errorf("alpha=%v: err=%v, want WithAlpha error", a, err)
		}
	}
	if _, err := runSeq(seq, WithAlpha(0.05)); err != nil {
		t.Errorf("alpha=0.05: unexpected error %v", err)
	}
	// A later valid option does not clear the error.
	if _, err := runSeq(seq, WithAlpha(0), WithAlpha(0.05)); err == nil {
		t.Error("invalid alpha followed by a valid one: want error")
	}
	// The first error wins.
	_, err := runSeq(seq, WithMethod(MethodDegenerate), WithAlpha(-1))
	if err == nil || !strings.Contains(err.Error(), "WithMethod") {
		t.Errorf("err=%v, want the earlier WithMethod error", err)
	}
}

// TestSummaryInvalidAlphaNoPanic checks that Summary of a hand-built Result does not panic.
func TestSummaryInvalidAlphaNoPanic(t *testing.T) {
	t.Parallel()
	z := 1.0
	for _, a := range []float64{0, -1, 3, math.NaN()} {
		s := Result{Method: MethodNormal, N1: 11, N2: 11, N: 22, Z: z, Alpha: a}.Summary()
		if !strings.Contains(s, "n/a") {
			t.Errorf("alpha=%v: Summary should mark the critical value n/a:\n%s", a, s)
		}
	}
}

// mustSeq returns a sequence with n1 trues, n2 falses and r runs, failing the test if none exists.
func mustSeq(t *testing.T, n1, n2, r int) []bool {
	t.Helper()
	seq, ok := seqWithRuns(n1, n2, r)
	if !ok {
		t.Fatalf("no sequence with n1=%d n2=%d r=%d", n1, n2, r)
	}
	return seq
}

// swedEisenhartTableII is Table II ("Significance levels of u") of Swed, F. S. & Eisenhart, C. (1943),
// "Tables for Testing Randomness of Grouping in a Sequence of Alternatives", Ann. Math. Statist.
// 14(1), 66–87, doi:10.1214/aoms/1177731494, transcribed as printed for m ≤ n ≤ 20.
// Columns: m n u.005 u.01 u.025 u.05 u.95 u.975 u.99 u.995 ("-" = blank cell).
// For ε < .5, u_ε is the largest u' with P{u ≤ u'} ≤ ε; for ε > .5, the smallest u' with P{u ≤ u'} ≥ ε.
const swedEisenhartTableII = `
 2  2   -  -  -  -  4  4  4  4
 2  3   -  -  -  -  5  5  5  5
 2  4   -  -  -  -  5  5  5  5
 2  5   -  -  -  -  5  5  5  5
 2  6   -  -  -  -  5  5  5  5
 2  7   -  -  -  -  5  5  5  5
 2  8   -  -  -  2  5  5  5  5
 2  9   -  -  -  2  5  5  5  5
 2 10   -  -  -  2  5  5  5  5
 2 11   -  -  -  2  5  5  5  5
 2 12   -  -  2  2  5  5  5  5
 2 13   -  -  2  2  5  5  5  5
 2 14   -  -  2  2  5  5  5  5
 2 15   -  -  2  2  5  5  5  5
 2 16   -  -  2  2  5  5  5  5
 2 17   -  -  2  2  5  5  5  5
 2 18   -  -  2  2  5  5  5  5
 2 19   -  2  2  2  5  5  5  5
 2 20   -  2  2  2  5  5  5  5
 3  3   -  -  -  -  6  6  6  6
 3  4   -  -  -  -  6  7  7  7
 3  5   -  -  -  2  7  7  7  7
 3  6   -  -  2  2  7  7  7  7
 3  7   -  -  2  2  7  7  7  7
 3  8   -  -  2  2  7  7  7  7
 3  9   -  2  2  2  7  7  7  7
 3 10   -  2  2  3  7  7  7  7
 3 11   -  2  2  3  7  7  7  7
 3 12   2  2  2  3  7  7  7  7
 3 13   2  2  2  3  7  7  7  7
 3 14   2  2  2  3  7  7  7  7
 3 15   2  2  3  3  7  7  7  7
 3 16   2  2  3  3  7  7  7  7
 3 17   2  2  3  3  7  7  7  7
 3 18   2  2  3  3  7  7  7  7
 3 19   2  2  3  3  7  7  7  7
 3 20   2  2  3  3  7  7  7  7
 4  4   -  -  -  2  7  8  8  8
 4  5   -  -  2  2  8  8  8  9
 4  6   -  2  2  3  8  8  9  9
 4  7   -  2  2  3  8  9  9  9
 4  8   2  2  3  3  9  9  9  9
 4  9   2  2  3  3  9  9  9  9
 4 10   2  2  3  3  9  9  9  9
 4 11   2  2  3  3  9  9  9  9
 4 12   2  3  3  4  9  9  9  9
 4 13   2  3  3  4  9  9  9  9
 4 14   2  3  3  4  9  9  9  9
 4 15   3  3  3  4  9  9  9  9
 4 16   3  3  4  4  9  9  9  9
 4 17   3  3  4  4  9  9  9  9
 4 18   3  3  4  4  9  9  9  9
 4 19   3  3  4  4  9  9  9  9
 4 20   3  3  4  4  9  9  9  9
 5  5   -  2  2  3  8  9  9 10
 5  6   2  2  3  3  9  9 10 10
 5  7   2  2  3  3  9 10 10 11
 5  8   2  2  3  3 10 10 11 11
 5  9   2  3  3  4 10 11 11 11
 5 10   3  3  3  4 10 11 11 11
 5 11   3  3  4  4 11 11 11 11
 5 12   3  3  4  4 11 11 11 11
 5 13   3  3  4  4 11 11 11 11
 5 14   3  3  4  5 11 11 11 11
 5 15   3  4  4  5 11 11 11 11
 5 16   3  4  4  5 11 11 11 11
 5 17   3  4  4  5 11 11 11 11
 5 18   4  4  5  5 11 11 11 11
 5 19   4  4  5  5 11 11 11 11
 5 20   4  4  5  5 11 11 11 11
 6  6   2  2  3  3 10 10 11 11
 6  7   2  3  3  4 10 11 11 12
 6  8   3  3  3  4 11 11 12 12
 6  9   3  3  4  4 11 12 12 13
 6 10   3  3  4  5 11 12 13 13
 6 11   3  4  4  5 12 12 13 13
 6 12   3  4  4  5 12 12 13 13
 6 13   3  4  5  5 12 13 13 13
 6 14   4  4  5  5 12 13 13 13
 6 15   4  4  5  6 13 13 13 13
 6 16   4  4  5  6 13 13 13 13
 6 17   4  5  5  6 13 13 13 13
 6 18   4  5  5  6 13 13 13 13
 6 19   4  5  6  6 13 13 13 13
 6 20   4  5  6  6 13 13 13 13
 7  7   3  3  3  4 11 12 12 12
 7  8   3  3  4  4 12 12 13 13
 7  9   3  4  4  5 12 13 13 14
 7 10   3  4  5  5 12 13 14 14
 7 11   4  4  5  5 13 13 14 14
 7 12   4  4  5  6 13 13 14 15
 7 13   4  5  5  6 13 14 15 15
 7 14   4  5  5  6 13 14 15 15
 7 15   4  5  6  6 14 14 15 15
 7 16   5  5  6  6 14 15 15 15
 7 17   5  5  6  7 14 15 15 15
 7 18   5  5  6  7 14 15 15 15
 7 19   5  6  6  7 14 15 15 15
 7 20   5  6  6  7 14 15 15 15
 8  8   3  4  4  5 12 13 13 14
 8  9   3  4  5  5 13 13 14 14
 8 10   4  4  5  6 13 14 14 15
 8 11   4  5  5  6 14 14 15 15
 8 12   4  5  6  6 14 15 15 16
 8 13   5  5  6  6 14 15 16 16
 8 14   5  5  6  7 15 15 16 16
 8 15   5  5  6  7 15 15 16 17
 8 16   5  6  6  7 15 16 16 17
 8 17   5  6  7  7 15 16 17 17
 8 18   6  6  7  8 15 16 17 17
 8 19   6  6  7  8 15 16 17 17
 8 20   6  6  7  8 16 16 17 17
 9  9   4  4  5  6 13 14 15 15
 9 10   4  5  5  6 14 15 15 16
 9 11   5  5  6  6 14 15 16 16
 9 12   5  5  6  7 15 15 16 17
 9 13   5  6  6  7 15 16 17 17
 9 14   5  6  7  7 16 16 17 17
 9 15   6  6  7  8 16 17 17 18
 9 16   6  6  7  8 16 17 17 18
 9 17   6  7  7  8 16 17 18 18
 9 18   6  7  8  8 17 17 18 19
 9 19   6  7  8  8 17 17 18 19
 9 20   7  7  8  9 17 17 18 19
10 10   5  5  6  6 15 15 16 16
10 11   5  5  6  7 15 16 17 17
10 12   5  6  7  7 16 16 17 18
10 13   5  6  7  8 16 17 18 18
10 14   6  6  7  8 16 17 18 18
10 15   6  7  7  8 17 17 18 19
10 16   6  7  8  8 17 18 19 19
10 17   7  7  8  9 17 18 19 19
10 18   7  7  8  9 18 18 19 20
10 19   7  8  8  9 18 19 19 20
10 20   7  8  9  9 18 19 19 20
11 11   5  6  7  7 16 16 17 18
11 12   6  6  7  8 16 17 18 18
11 13   6  6  7  8 17 18 18 19
11 14   6  7  8  8 17 18 19 19
11 15   7  7  8  9 18 18 19 20
11 16   7  7  8  9 18 19 20 20
11 17   7  8  9  9 18 19 20 21
11 18   7  8  9 10 19 19 20 21
11 19   8  8  9 10 19 20 21 21
11 20   8  8  9 10 19 20 21 21
12 12   6  7  7  8 17 18 18 19
12 13   6  7  8  9 17 18 19 20
12 14   7  7  8  9 18 19 20 20
12 15   7  8  8  9 18 19 20 21
12 16   7  8  9 10 19 20 21 21
12 17   8  8  9 10 19 20 21 21
12 18   8  8  9 10 20 20 21 22
12 19   8  9 10 10 20 21 22 22
12 20   8  9 10 11 20 21 22 22
13 13   7  7  8  9 18 19 20 20
13 14   7  8  9  9 19 19 20 21
13 15   7  8  9 10 19 20 21 21
13 16   8  8  9 10 20 20 21 22
13 17   8  9 10 10 20 21 22 22
13 18   8  9 10 11 20 21 22 23
13 19   9  9 10 11 21 22 23 23
13 20   9 10 10 11 21 22 23 23
14 14   7  8  9 10 19 20 21 22
14 15   8  8  9 10 20 21 22 22
14 16   8  9 10 11 20 21 22 23
14 17   8  9 10 11 21 22 23 23
14 18   9  9 10 11 21 22 23 24
14 19   9 10 11 12 22 22 23 24
14 20   9 10 11 12 22 23 24 24
15 15   8  9 10 11 20 21 22 23
15 16   9  9 10 11 21 22 23 23
15 17   9 10 11 11 21 22 23 24
15 18   9 10 11 12 22 23 24 24
15 19  10 10 11 12 22 23 24 25
15 20  10 11 12 12 23 24 25 25
16 16   9 10 11 11 22 22 23 24
16 17   9 10 11 12 22 23 24 25
16 18  10 10 11 12 23 24 25 25
16 19  10 11 12 13 23 24 25 26
16 20  10 11 12 13 24 24 25 26
17 17  10 10 11 12 23 24 25 25
17 18  10 11 12 13 23 24 25 26
17 19  10 11 12 13 24 25 26 26
17 20  11 11 13 13 24 25 26 27
18 18  11 11 12 13 24 25 26 26
18 19  11 12 13 14 24 25 26 27
18 20  11 12 13 14 25 26 27 28
19 19  11 12 13 14 25 26 27 28
19 20  12 12 13 14 26 26 28 28
20 20  12 13 14 15 26 27 28 29
`

// swedEisenhartErrata lists the two printed cells that contradict the paper's own definition and its
// Table I, keyed by {m, n, column index} (0 = u.005 … 7 = u.995). The test checks that the transcription
// still holds the printed value and expects the value implied by the definition.
//   - m=3, n=14, u.025: printed 2. Table I gives P{u ≤ 3} = .0250000 (exactly 1/40 ≤ .025), so the
//     definition gives 3; the table treated the tie as not significant.
//   - m=7, n=20, u.95: printed 14. Table I gives P{u ≤ 14} = .9432587 < .95, so the definition gives 15.
var swedEisenhartErrata = map[[3]int]struct{ printed, want int }{
	{3, 14, 2}: {printed: 2, want: 3},
	{7, 20, 4}: {printed: 14, want: 15},
}

// TestSwedEisenhartTableII checks the exact method's critical bounds against all 1520 printed cells of
// Table II at α = 0.01, 0.02, 0.05 and 0.10 (two-sided). L = u_{α/2} (blank cell → sentinel 1);
// U = u_{1−α/2} + 1, except U = N+2 (sentinel) when u_{1−α/2} is the largest possible run count.
func TestSwedEisenhartTableII(t *testing.T) {
	t.Parallel()
	alphas := []float64{0.01, 0.02, 0.05, 0.10} // pairs (u.005,u.995), (u.01,u.99), (u.025,u.975), (u.05,u.95)
	lowerCol := []int{0, 1, 2, 3}
	upperCol := []int{7, 6, 5, 4}
	seen := map[[2]int]bool{}
	errataHits := 0
	for _, line := range strings.Split(strings.TrimSpace(swedEisenhartTableII), "\n") {
		f := strings.Fields(line)
		if len(f) != 10 {
			t.Fatalf("bad table line %q", line)
		}
		m, errM := strconv.Atoi(f[0])
		n, errN := strconv.Atoi(f[1])
		if errM != nil || errN != nil || m < 2 || m > n || n > 20 || seen[[2]int{m, n}] {
			t.Fatalf("bad or duplicate row key in %q", line)
		}
		seen[[2]int{m, n}] = true
		rMin, rMax := runsSupport(m, n)
		cell := func(col int) (int, bool) {
			if f[2+col] == "-" {
				return 0, false
			}
			v, err := strconv.Atoi(f[2+col])
			if err != nil || v < rMin || v > rMax {
				t.Fatalf("m=%d n=%d col %d: cell %q is not a run count in [%d,%d]", m, n, col, f[2+col], rMin, rMax)
			}
			if e, ok := swedEisenhartErrata[[3]int{m, n, col}]; ok {
				if v != e.printed {
					t.Fatalf("m=%d n=%d col %d: erratum expects printed %d, transcription has %d", m, n, col, e.printed, v)
				}
				errataHits++
				return e.want, true
			}
			return v, true
		}
		for i, alpha := range alphas {
			wantL := 1
			if u, ok := cell(lowerCol[i]); ok {
				wantL = u
			}
			u, ok := cell(upperCol[i])
			if !ok {
				t.Fatalf("m=%d n=%d: upper cell is blank", m, n)
			}
			wantU := u + 1
			if u == rMax {
				wantU = m + n + 2
			}
			L, U := criticalBounds(m, n, alpha)
			if L != wantL || U != wantU {
				t.Errorf("m=%d n=%d alpha=%v: bounds (%d,%d), Table II gives (%d,%d)", m, n, alpha, L, U, wantL, wantU)
			}
		}
	}
	if len(seen) != 190 {
		t.Errorf("table has %d rows, want 190 (2 ≤ m ≤ n ≤ 20)", len(seen))
	}
	if errataHits != len(swedEisenhartErrata) {
		t.Errorf("%d errata used, want %d", errataHits, len(swedEisenhartErrata))
	}
}

// TestSwedEisenhartWorkedExamples checks the probabilities quoted in the text of Swed & Eisenhart
// (1943), pp. 66–69, to the printed precision.
func TestSwedEisenhartWorkedExamples(t *testing.T) {
	t.Parallel()
	cases := []struct {
		m, n, u int
		cdf     float64 // P{u ≤ u'}
		tol     float64
	}{
		{5, 5, 2, 1.0 / 126, 1e-15},  // f_2 / C(10,5)
		{5, 5, 3, 10.0 / 252, 1e-15}, // P{u ≤ 3} = 1/126 + 8/252
		{5, 20, 5, 0.0183512, 5e-8},  // diseased plants
		{20, 20, 15, 0.038, 5e-4},    // corrosion measurements
		{5, 11, 10, 0.9423077, 5e-8}, // lunch counter: P = 1 − .9423077
		{6, 10, 12, 0.9895105, 5e-8}, // lunch counter, one more customer
		{8, 8, 4, 0.0088578, 5e-8},   // steer calves
	}
	for _, c := range cases {
		cdf := new(big.Rat)
		pmf := runsPMFRat(c.m, c.n)
		for r, p := range pmf {
			if r <= c.u {
				cdf.Add(cdf, p)
			}
		}
		got, _ := cdf.Float64()
		if math.Abs(got-c.cdf) > c.tol {
			t.Errorf("m=%d n=%d: P{u ≤ %d} = %.7f, paper gives %v", c.m, c.n, c.u, got, c.cdf)
		}
	}
}

// TestCrossCheckOtherSoftware compares results with values published by other implementations.
// Two-sided exact p-values differ by convention: this library doubles the smaller tail (as Octave
// and MATLAB do), while SPSS sums P(R = r') over |r' − E| ≥ |r − E|; the SPSS values are therefore
// reproduced from the independent reference distribution, not from the library.
func TestCrossCheckOtherSoftware(t *testing.T) {
	t.Parallel()
	near := func(name string, got, want, tol float64) {
		t.Helper()
		if math.Abs(got-want) > tol {
			t.Errorf("%s = %.10g, want %.10g ± %g", name, got, want, tol)
		}
	}
	bits := func(s string) []bool {
		out := make([]bool, len(s))
		for i, c := range s {
			out[i] = c == '1'
		}
		return out
	}
	spssP := func(d refDist, n1, n2, r int) float64 {
		E := 1 + 2*float64(n1)*float64(n2)/float64(n1+n2)
		sum := new(big.Rat)
		for rr, p := range d.pmf {
			if p.Sign() != 0 && math.Abs(float64(rr)-E) >= math.Abs(float64(r)-E)-1e-9 {
				sum.Add(sum, p)
			}
		}
		f, _ := sum.Float64()
		return f
	}

	// GNU Octave statistics package, runstest.m built-in tests
	// (https://github.com/gnu-octave/statistics/blob/main/inst/Hypothesis_Testing/runstest.m):
	// NIST LEW.DAT about its median: exact p = 0.008562 (±1e-6), corrected z = 2.6229 (±1e-4).
	sorted := append([]float64(nil), lewData...)
	sort.Float64s(sorted)
	median := (sorted[99] + sorted[100]) / 2
	lewKinds, err := CountAboveBelow(lewData, median)
	if err != nil || lewKinds.N1+lewKinds.N2 != 200 {
		t.Fatalf("LEW coding: %+v, %v", lewKinds, err)
	}
	lew, err := Test(lewKinds)
	if err != nil || lew.Method != MethodExact || !lew.Reject {
		t.Fatalf("LEW exact: %+v, %v", lew, err)
	}
	near("Octave LEW exact p", lew.PValue, 0.008562, 1e-6)
	lewN, err := Test(lewKinds, WithMethod(MethodNormal))
	if err != nil {
		t.Fatal(err)
	}
	near("Octave LEW corrected z", lewN.Z, 2.6229, 1e-4)

	// Octave: x = [45 -60 1.225 55.4 -9 27] about its median: 5 runs of 3/3, exact p = 0.6, corrected
	// z = 0.456435464587638 and normal p = 0.6481 (±1e-4).
	small := []bool{true, false, false, true, false, true}
	ex, err := runSeq(small)
	if err != nil || ex.Runs != 5 {
		t.Fatalf("Octave small: %+v, %v", ex, err)
	}
	near("Octave small exact p", ex.PValue, 0.6, 1e-14)
	E, Var := computeExpectedAndVariance(3, 3, 6)
	nr := computeNormalApproximation(3, 3, 6, 5, E, Var, 0.05, true)
	near("Octave small corrected z", nr.Z, 0.456435464587638, 1e-14)
	near("Octave small normal p", nr.PValue, 0.6481, 1e-4)

	// SPSS Exact Tests 7.0 manual, chapter 4 "Runs Test", Figures 4.3 and 4.5 (pp. 53–55).
	// Aggression scores: 12/12, 10 runs; Z = −1.044, asymptotic .297, exact .301, point .081.
	agg := bits("101111011100001001110000")
	res, err := runSeq(agg)
	if err != nil || res.N1 != 12 || res.N2 != 12 || res.Runs != 10 {
		t.Fatalf("SPSS aggression: %+v, %v", res, err)
	}
	d := newRefDist(12, 12)
	point, _ := d.pmf[10].Float64()
	near("SPSS aggression exact p", res.PValue, 0.301, 5e-4)
	near("SPSS aggression exact p (SPSS rule)", spssP(d, 12, 12, 10), 0.301, 5e-4)
	near("SPSS aggression point probability", point, 0.081, 5e-4)
	resN, err := runSeq(agg, WithMethod(MethodNormal))
	if err != nil {
		t.Fatal(err)
	}
	near("SPSS aggression Z", resN.Z, -1.044, 5e-4)
	near("SPSS aggression asymptotic p", resN.PValue, 0.297, 5e-4)

	// Small data set 1111000011: 6/4, 3 runs; Z = −1.616, asymptotic .106, exact .071, point .038.
	// Here the conventions differ: doubling gives 2·P(R ≤ 3) = 2/21 ≈ 0.0952.
	sm, err := runSeq(bits("1111000011"))
	if err != nil || sm.N1 != 6 || sm.N2 != 4 || sm.Runs != 3 {
		t.Fatalf("SPSS small: %+v, %v", sm, err)
	}
	d = newRefDist(6, 4)
	point, _ = d.pmf[3].Float64()
	near("SPSS small exact p (doubled)", sm.PValue, 2.0/21, 1e-15)
	near("SPSS small exact p (SPSS rule)", spssP(d, 6, 4, 3), 0.071, 5e-4)
	near("SPSS small point probability", point, 0.038, 5e-4)
	E, Var = computeExpectedAndVariance(6, 4, 10)
	nr = computeNormalApproximation(6, 4, 10, 3, E, Var, 0.05, true)
	near("SPSS small Z", nr.Z, -1.616, 5e-4)
	near("SPSS small asymptotic p", nr.PValue, 0.106, 5e-4)

	// Julia HypothesisTests.jl, test/wald_wolfowitz.jl: 500 below and 500 above the median, 2 runs,
	// uncorrected z = −31.575 (±1e-3), p = 8.052e-219 (±1e-222).
	blocks := make([]bool, 1000)
	for i := 500; i < 1000; i++ {
		blocks[i] = true
	}
	jl, err := runSeq(blocks, WithMethod(MethodNormal), WithContinuityCorrection(false))
	if err != nil {
		t.Fatal(err)
	}
	near("Julia z", jl.Z, -31.575, 1e-3)
	near("Julia p", jl.PValue, 8.052e-219, 1e-222)
}
