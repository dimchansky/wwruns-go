package wwruns

import (
	"errors"
	"fmt"
	"math"
	"slices"
)

// CountAboveBelow counts a numeric series in its real order as above threshold (N1) or below it (N2).
// Values equal to threshold are skipped, because they are neither above nor below; their neighbours
// then become adjacent. A typical threshold is a process target or centre line; use
// CountAboveBelowMedian for the sample median. For a series read one value at a time, call
// Counter.Add(x > threshold) and skip ties yourself.
//
// It returns an error if threshold or any value is NaN (naming its index), or if no value is left after
// skipping. Infinite values are fine.
func CountAboveBelow(xs []float64, threshold float64) (Counts, error) {
	if math.IsNaN(threshold) {
		return Counts{}, errors.New("wwruns: threshold is NaN")
	}
	var k Counter
	for i, x := range xs {
		switch {
		case math.IsNaN(x):
			return Counts{}, fmt.Errorf("wwruns: value at index %d is NaN", i)
		case x > threshold:
			k.Add(true)
		case x < threshold:
			k.Add(false)
		}
	}
	c := k.Counts()
	if c.N1+c.N2 == 0 {
		return Counts{}, fmt.Errorf("wwruns: no values left after skipping those equal to %v", threshold)
	}
	return c, nil
}

// CountAboveBelowMedian counts a numeric series as above (N1) or below (N2) its own median, skipping
// values equal to the median, and returns the median used. This is the usual way to apply the runs test
// to measurements: too few runs then means that high and low values come in stretches. It needs the
// whole series in memory (to find the median) and sorts a copy of it.
//
// The median is the middle value for an odd number of values and the mean of the two middle values for an
// even number. Many values equal to the median shrink the sample and can make the two kinds unequal in
// number. It returns an error for empty input, NaN values, an undefined median (the two middle values are
// −Inf and +Inf), or when every value equals the median.
func CountAboveBelowMedian(xs []float64) (c Counts, median float64, err error) {
	if len(xs) == 0 {
		return Counts{}, 0, errors.New("wwruns: empty input")
	}
	for i, x := range xs {
		if math.IsNaN(x) {
			return Counts{}, 0, fmt.Errorf("wwruns: value at index %d is NaN", i)
		}
	}
	sorted := slices.Clone(xs)
	slices.Sort(sorted)
	n := len(sorted)
	if n%2 == 1 {
		median = sorted[n/2]
	} else {
		median = sorted[n/2-1]/2 + sorted[n/2]/2
	}
	if math.IsNaN(median) {
		return Counts{}, 0, errors.New("wwruns: median is undefined (middle values are -Inf and +Inf)")
	}
	c, err = CountAboveBelow(xs, median)
	if err != nil {
		return Counts{}, median, fmt.Errorf("wwruns: every value equals the median %v", median)
	}
	return c, median, nil
}
