package wwruns

import (
	"fmt"
	"math/big"
	"strconv"
	"strings"
	"testing"
)

// ────────────────────────────────────────────────────────────────────────────
// Test helper functions
// ────────────────────────────────────────────────────────────────────────────

// ratAlpha converts a float64 alpha to exact *big.Rat using decimal string parsing.
// Falls back to SetFloat64 if string parsing fails.
func ratAlpha(a float64) *big.Rat {
	alphaStr := strconv.FormatFloat(a, 'g', -1, 64)
	alphaRat := new(big.Rat)
	if _, ok := alphaRat.SetString(alphaStr); !ok {
		alphaRat.SetFloat64(a) // fallback
	}
	return alphaRat
}

// leftTail computes the left tail probability sum_{r=rMin..L} pmf[r].
func leftTail(pmf map[int]*big.Rat, n1, n2, L int) *big.Rat {
	rMin, _ := runsSupport(n1, n2)
	tail := new(big.Rat)
	for r := rMin; r <= L; r++ {
		if p, ok := pmf[r]; ok {
			tail.Add(tail, p)
		}
	}
	return tail
}

// rightTail computes the right tail probability sum_{r=U..rMax} pmf[r].
func rightTail(pmf map[int]*big.Rat, n1, n2, U int) *big.Rat {
	_, rMax := runsSupport(n1, n2)
	tail := new(big.Rat)
	for r := U; r <= rMax; r++ {
		if p, ok := pmf[r]; ok {
			tail.Add(tail, p)
		}
	}
	return tail
}

// ────────────────────────────────────────────────────────────────────────────
// Tests for exact arithmetic implementation
// ────────────────────────────────────────────────────────────────────────────

// TestPMFRatSumsToOne verifies that the exact rational PMF sums to exactly 1
// for various (n1, n2) pairs.
func TestPMFRatSumsToOne(t *testing.T) {
	cases := []struct{ n1, n2 int }{
		{2, 2},
		{2, 3},
		{3, 3},
		{4, 5},
		{10, 10},
		{12, 8},
		{15, 15},
	}

	one := big.NewRat(1, 1)

	for _, tc := range cases {
		t.Run(fmt.Sprintf("n1=%d_n2=%d", tc.n1, tc.n2), func(t *testing.T) {
			t.Parallel()
			pmf := runsPMFRat(tc.n1, tc.n2)

			sum := new(big.Rat)
			for _, p := range pmf {
				sum.Add(sum, p)
			}

			if sum.Cmp(one) != 0 {
				t.Errorf("PMF sum = %v, want exactly 1", sum.RatString())
			}
		})
	}
}

// TestBoundsValidityExact verifies that critical bounds satisfy conservative α/2 constraints
// using exact rational arithmetic (table-style bounds: tails ≤ α/2).
func TestBoundsValidityExact(t *testing.T) {
	alpha := 0.05
	alphaRat := big.NewRat(1, 20)                             // exact 0.05
	halfAlpha := new(big.Rat).Quo(alphaRat, big.NewRat(2, 1)) // exact 1/40

	for n1 := 2; n1 <= 12; n1++ {
		for n2 := n1; n2 <= 12; n2++ {
			t.Run(fmt.Sprintf("n1=%d_n2=%d", n1, n2), func(t *testing.T) {
				t.Parallel()
				pmf := runsPMFRat(n1, n2)
				L, U := criticalBounds(n1, n2, alpha)

				rMin, rMax := runsSupport(n1, n2)

				// Compute left tail sum: sum_{r=rMin..L} pmf[r]
				leftTail := new(big.Rat)
				for r := rMin; r <= L; r++ {
					leftTail.Add(leftTail, pmf[r])
				}

				// Compute right tail sum: sum_{r=U..rMax} pmf[r]
				rightTail := new(big.Rat)
				for r := U; r <= rMax; r++ {
					rightTail.Add(rightTail, pmf[r])
				}

				// Conservative bounds: both tails should be <= α/2
				if leftTail.Cmp(halfAlpha) > 0 {
					leftF, _ := leftTail.Float64()
					t.Errorf("Left tail P(R≤%d) = %.6f > α/2 = 0.025 (not conservative)", L, leftF)
				}
				if rightTail.Cmp(halfAlpha) > 0 {
					rightF, _ := rightTail.Float64()
					t.Errorf("Right tail P(R≥%d) = %.6f > α/2 = 0.025 (not conservative)", U, rightF)
				}

				// L is maximal: moving one step toward center (L+1) would exceed α/2
				if L+1 <= rMax {
					if pNext, ok := pmf[L+1]; ok {
						leftTailNext := new(big.Rat).Set(leftTail)
						leftTailNext.Add(leftTailNext, pNext)
						if leftTailNext.Cmp(halfAlpha) <= 0 {
							leftNextF, _ := leftTailNext.Float64()
							t.Errorf("L+1 = %d also satisfies constraint (%.6f ≤ 0.025), L should be larger", L+1, leftNextF)
						}
					}
				}

				// U is minimal: moving one step toward center (U-1) would exceed α/2
				if U-1 >= rMin {
					if pPrev, ok := pmf[U-1]; ok {
						rightTailPrev := new(big.Rat).Set(rightTail)
						rightTailPrev.Add(rightTailPrev, pPrev)
						if rightTailPrev.Cmp(halfAlpha) <= 0 {
							rightPrevF, _ := rightTailPrev.Float64()
							t.Errorf("U-1 = %d also satisfies constraint (%.6f ≤ 0.025), U should be smaller", U-1, rightPrevF)
						}
					}
				}
			})
		}
	}
}

// TestSymmetryBoundsAndPMF verifies that PMF and critical bounds are symmetric
// under swapping (n1, n2).
func TestSymmetryBoundsAndPMF(t *testing.T) {
	cases := []struct{ n1, n2 int }{
		{2, 3},
		{3, 5},
		{6, 6},
		{8, 10},
		{11, 11},
	}

	alpha := 0.05

	for _, tc := range cases {
		t.Run(fmt.Sprintf("n1=%d_n2=%d", tc.n1, tc.n2), func(t *testing.T) {
			t.Parallel()
			pmfA := runsPMFRat(tc.n1, tc.n2)
			pmfB := runsPMFRat(tc.n2, tc.n1)

			// Verify PMF symmetry
			rMin, rMax := runsSupport(tc.n1, tc.n2)
			for r := rMin; r <= rMax; r++ {
				pA, okA := pmfA[r]
				pB, okB := pmfB[r]
				if okA != okB {
					t.Errorf("PMF existence mismatch at r=%d: A=%v B=%v", r, okA, okB)
					continue
				}
				if okA && pA.Cmp(pB) != 0 {
					t.Errorf("PMF[%d] differs: A=%v B=%v", r, pA.RatString(), pB.RatString())
				}
			}

			// Verify critical bounds symmetry
			LA, UA := criticalBounds(tc.n1, tc.n2, alpha)
			LB, UB := criticalBounds(tc.n2, tc.n1, alpha)
			if LA != LB || UA != UB {
				t.Errorf("Bounds differ: (%d,%d,α=%.2f)→(%d,%d) vs (%d,%d,α=%.2f)→(%d,%d)",
					tc.n1, tc.n2, alpha, LA, UA, tc.n2, tc.n1, alpha, LB, UB)
			}
		})
	}
}

// TestAlphaVariantsExact verifies conservative bounds for different α values.
func TestAlphaVariantsExact(t *testing.T) {
	alphas := []float64{0.01, 0.05, 0.10}
	cases := []struct{ n1, n2 int }{
		{2, 2},
		{3, 4},
		{6, 6},
		{10, 7},
	}

	for _, alpha := range alphas {
		for _, tc := range cases {
			t.Run(fmt.Sprintf("alpha=%.2f_n1=%d_n2=%d", alpha, tc.n1, tc.n2), func(t *testing.T) {
				t.Parallel()
				pmf := runsPMFRat(tc.n1, tc.n2)
				L, U := criticalBounds(tc.n1, tc.n2, alpha)

				// Compute exact halfAlpha as *big.Rat
				alphaRat := ratAlpha(alpha)
				halfAlpha := new(big.Rat).Quo(alphaRat, big.NewRat(2, 1))

				// Check conservative bounds
				lt := leftTail(pmf, tc.n1, tc.n2, L)
				rt := rightTail(pmf, tc.n1, tc.n2, U)

				if lt.Cmp(halfAlpha) > 0 {
					ltF, _ := lt.Float64()
					t.Errorf("Left tail P(R≤%d)=%.6f > α/2=%.6f (not conservative)", L, ltF, alpha/2)
				}
				if rt.Cmp(halfAlpha) > 0 {
					rtF, _ := rt.Float64()
					t.Errorf("Right tail P(R≥%d)=%.6f > α/2=%.6f (not conservative)", U, rtF, alpha/2)
				}
			})
		}
	}
}

// TestDegenerateSequence verifies behavior for all-one-category inputs.
func TestDegenerateSequence(t *testing.T) {
	cases := []struct {
		name string
		seq  []int
		n    int
	}{
		{"single_value", []int{1}, 1},
		{"four_ones", []int{1, 1, 1, 1}, 4},
		{"ten_zeros", []int{0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, 10},
	}

	for _, tc := range cases {
		t.Run(tc.name, func(t *testing.T) {
			t.Parallel()
			result, err := runSeq(ints(tc.seq...))
			if err != nil {
				t.Fatalf("Test failed: %v", err)
			}

			if result.Method != MethodDegenerate {
				t.Errorf("Method = %v, want MethodDegenerate", result.Method)
			}
			if result.Reject {
				t.Errorf("Reject = true, want false for degenerate sequence")
			}
			if result.PValue != 1.0 {
				t.Errorf("PValue = %v, want 1.0", result.PValue)
			}
			if result.N != tc.n {
				t.Errorf("N = %d, want %d", result.N, tc.n)
			}
			if tc.n > 0 && result.Runs != 1 {
				t.Errorf("Runs = %d, want 1 for N=%d", result.Runs, tc.n)
			}
		})
	}
}

// TestWithMethodGuards verifies that WithMethod respects method constraints.
func TestWithMethodGuards(t *testing.T) {
	t.Run("normal_forced_invalid_small_counts", func(t *testing.T) {
		t.Parallel()
		// Small counts: n1=2, n2=1 -> normal approximation invalid
		seq := ints(0, 0, 1)
		_, err := runSeq(seq, WithMethod(MethodNormal))
		if err == nil {
			t.Fatal("Expected error when forcing normal with small counts, got nil")
		}
	})

	t.Run("exact_forced_valid_large_counts", func(t *testing.T) {
		t.Parallel()
		// Large counts: n1=12, n2=12 (alternating pattern)
		seq := make([]bool, 24)
		for i := 0; i < 12; i++ {
			seq[i] = false
			seq[i+12] = true
		}
		result, err := runSeq(seq, WithMethod(MethodExact))
		if err != nil {
			t.Fatalf("Test with forced exact failed: %v", err)
		}
		if result.Method != MethodExact {
			t.Errorf("Method = %v, want MethodExact", result.Method)
		}
	})

	t.Run("default_12_12_uses_exact", func(t *testing.T) {
		t.Parallel()
		// n1=12, n2=12 without forcing: N ≤ 10 000, so the exact method
		seq := make([]bool, 24)
		for i := 0; i < 12; i++ {
			seq[i] = false
			seq[i+12] = true
		}
		result, err := runSeq(seq)
		if err != nil {
			t.Fatalf("Test failed: %v", err)
		}
		if result.Method != MethodExact {
			t.Errorf("Method = %v, want MethodExact for (12,12)", result.Method)
		}
	})
}

// TestMethodSelectionBoundary checks the forced-normal guard at n = 10/11; the default boundary is
// covered by TestMethodSelectionDefaults.
func TestMethodSelectionBoundary(t *testing.T) {
	t.Run("force_normal_11_11_allowed", func(t *testing.T) {
		t.Parallel()
		// Build sequence with n1=11, n2=11
		seq := make([]bool, 22)
		for i := 0; i < 11; i++ {
			seq[i] = false
			seq[i+11] = true
		}
		result, err := runSeq(seq, WithMethod(MethodNormal))
		if err != nil {
			t.Fatalf("Test failed: %v", err)
		}
		if result.Method != MethodNormal {
			t.Errorf("Method = %v, want MethodNormal for forced (11,11)", result.Method)
		}
	})

	t.Run("force_normal_10_11_should_error", func(t *testing.T) {
		t.Parallel()
		// Build sequence with n1=10, n2=11
		seq := make([]bool, 21)
		for i := 0; i < 10; i++ {
			seq[i] = false
		}
		for i := 10; i < 21; i++ {
			seq[i] = true
		}
		_, err := runSeq(seq, WithMethod(MethodNormal))
		if err == nil {
			t.Fatal("Expected error when forcing normal with (10,11), got nil")
		}
	})
}

// TestEmptyInputBehavior verifies that empty input returns an error.
func TestEmptyInputBehavior(t *testing.T) {
	t.Parallel()
	_, err := runSeq(nil)
	if err == nil {
		t.Fatal("Expected error for empty input, got nil")
	}
	errMsg := err.Error()
	if errMsg == "" {
		t.Error("Error message is empty")
	}
	// Check that error mentions "empty" or "non-empty"
	if !strings.Contains(errMsg, "empty") && !strings.Contains(errMsg, "non-empty") {
		t.Errorf("Error message should mention 'empty', got: %s", errMsg)
	}
}

// TestSummaryGolden verifies the Summary() output format against a golden string.
func TestSummaryGolden(t *testing.T) {
	t.Parallel()
	seq := ints(0, 1, 1, 0, 0, 1)
	result, err := runSeq(seq, WithAlpha(0.05))
	if err != nil {
		t.Fatalf("Test failed: %v", err)
	}

	summary := result.Summary()

	// Golden string - key elements we expect to see
	expectedContains := []string{
		"Wald–Wolfowitz Runs Test",
		"two-sided",
		"H0: every ordering of these n1 and n2 values is equally likely",
		"In plain words:",
		"Counts: n1 = 3, n2 = 3, N = 6",
		"Observed runs: R = 4",
		"Expected E[R] = 4.0000",
		"Method: exact",
		"α = 0.05",
		"Decision:",
	}

	for _, expected := range expectedContains {
		if !strings.Contains(summary, expected) {
			t.Errorf("Summary missing expected substring: %q\nFull summary:\n%s", expected, summary)
		}
	}

	// Verify it's not empty
	if len(summary) < 100 {
		t.Errorf("Summary seems too short (%d chars), expected detailed output", len(summary))
	}
}

// TestSummaryGolden_Normal verifies the Summary() output format for normal method.
func TestSummaryGolden_Normal(t *testing.T) {
	t.Parallel()
	// Build sequence with n1=11, n2=11; the normal method is forced below
	seq := make([]bool, 22)
	for i := 0; i < 11; i++ {
		seq[i] = false
		seq[i+11] = true
	}

	result, err := runSeq(seq, WithAlpha(0.05), WithMethod(MethodNormal))
	if err != nil {
		t.Fatalf("Test failed: %v", err)
	}

	summary := result.Summary()

	// Golden string - key elements we expect to see for normal method
	expectedContains := []string{
		"Wald–Wolfowitz Runs Test",
		"two-sided",
		"Counts: n1 = 11, n2 = 11, N = 22",
		"Method: normal",
		"α = 0.05",
		"Decision:",
	}

	for _, expected := range expectedContains {
		if !strings.Contains(summary, expected) {
			t.Errorf("Summary missing expected substring: %q\nFull summary:\n%s", expected, summary)
		}
	}

	// Verify it's not empty or truncated
	if len(summary) < 150 {
		t.Errorf("Summary seems too short (%d chars), expected detailed output", len(summary))
	}
}

// TestDecisionAtBoundsExtremes validates decision logic at sentinel bounds
// using blocky (minimal runs) and alternating (maximal runs) sequences.
func TestDecisionAtBoundsExtremes(t *testing.T) {
	cases := []struct{ n1, n2 int }{
		{2, 2},
		{3, 4},
		{6, 6},
		{10, 7},
	}

	alpha := 0.05

	for _, tc := range cases {
		t.Run(fmt.Sprintf("n1=%d_n2=%d", tc.n1, tc.n2), func(t *testing.T) {
			t.Parallel()

			L, U := criticalBounds(tc.n1, tc.n2, alpha)
			_, rMax := runsSupport(tc.n1, tc.n2)

			// Build blocky sequence: n1 ones (true) then n2 zeros → minimal runs (R = 2)
			blocky := make([]int, tc.n1+tc.n2)
			for i := 0; i < tc.n1; i++ {
				blocky[i] = 1
			}
			for i := tc.n1; i < tc.n1+tc.n2; i++ {
				blocky[i] = 0
			}

			resultBlocky, err := runSeq(ints(blocky...), WithAlpha(alpha))
			if err != nil {
				t.Fatalf("Test blocky failed: %v", err)
			}
			if resultBlocky.N1 != tc.n1 || resultBlocky.N2 != tc.n2 {
				t.Fatalf("blocky counts (%d,%d), want (%d,%d)", resultBlocky.N1, resultBlocky.N2, tc.n1, tc.n2)
			}

			// Sanity: blocky should have exactly 2 runs
			if resultBlocky.Runs != 2 {
				t.Errorf("Blocky runs = %d, want 2", resultBlocky.Runs)
			}

			// Check decision for blocky
			if 2 <= L {
				if !resultBlocky.Reject {
					t.Errorf("Blocky: expected Reject=true (R=2 <= L=%d), got false", L)
				}
				if resultBlocky.Why != ReasonTooFew {
					t.Errorf("Blocky: expected Why=ReasonTooFew, got %v", resultBlocky.Why)
				}
			} else {
				if resultBlocky.Reject {
					t.Errorf("Blocky: expected Reject=false (R=2 > L=%d), got true", L)
				}
			}

			// Build alternating sequence to maximize runs → R = rMax
			// Strategy: start with larger group to achieve rMax = 2*min + (0 or 1)
			var alternating []int
			if tc.n1 >= tc.n2 {
				// Start with 1 = true (n1 group is larger or equal)
				for i := 0; i < tc.n2; i++ {
					alternating = append(alternating, 1, 0)
				}
				for i := 0; i < tc.n1-tc.n2; i++ {
					alternating = append(alternating, 1)
				}
			} else {
				// Start with 0 = false (n2 group is larger)
				for i := 0; i < tc.n1; i++ {
					alternating = append(alternating, 0, 1)
				}
				for i := 0; i < tc.n2-tc.n1; i++ {
					alternating = append(alternating, 0)
				}
			}

			resultAlt, err := runSeq(ints(alternating...), WithAlpha(alpha))
			if err != nil {
				t.Fatalf("Test alternating failed: %v", err)
			}
			if resultAlt.N1 != tc.n1 || resultAlt.N2 != tc.n2 {
				t.Fatalf("alternating counts (%d,%d), want (%d,%d)", resultAlt.N1, resultAlt.N2, tc.n1, tc.n2)
			}

			// Sanity: alternating should have exactly rMax runs
			if resultAlt.Runs != rMax {
				t.Errorf("Alternating runs = %d, want rMax = %d", resultAlt.Runs, rMax)
			}

			// Check decision for alternating
			if rMax >= U {
				if !resultAlt.Reject {
					t.Errorf("Alternating: expected Reject=true (R=%d >= U=%d), got false", rMax, U)
				}
				if resultAlt.Why != ReasonTooMany {
					t.Errorf("Alternating: expected Why=ReasonTooMany, got %v", resultAlt.Why)
				}
			} else {
				if resultAlt.Reject {
					t.Errorf("Alternating: expected Reject=false (R=%d < U=%d), got true", rMax, U)
				}
			}
		})
	}
}

// ints turns 0/1 values into the []bool counted for Test (non-zero is true).
func ints(xs ...int) []bool {
	out := make([]bool, len(xs))
	for i, x := range xs {
		out[i] = x != 0
	}
	return out
}
