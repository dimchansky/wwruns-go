package wwruns

import "fmt"

// Counter accumulates Counts one value at a time, in constant memory: true values are counted in N1,
// false values in N2. The zero value is ready to use. Use it for any source, for example a file read
// line by line, database rows or an iterator, and check the source's own error before testing:
//
//	var k wwruns.Counter
//	for sc.Scan() {
//		k.Add(sc.Text() == "failed")
//	}
//	if err := sc.Err(); err != nil {
//		return err // otherwise only part of the data would be tested
//	}
//	res, err := wwruns.Test(k.Counts())
type Counter struct {
	c    Counts
	last bool
}

// Add appends one value to the sequence.
func (k *Counter) Add(v bool) {
	if k.c.N1+k.c.N2 == 0 || v != k.last {
		k.c.Runs++
	}
	if v {
		k.c.N1++
	} else {
		k.c.N2++
	}
	k.last = v
}

// Counts returns the counts of the values added so far.
func (k *Counter) Counts() Counts { return k.c }

// CountLabels counts a sequence of two named values in their real order: elements equal to positive
// are counted in N1, elements equal to negative in N2. Saying which value is which fixes the meaning
// of N1, N2 and the report. For a []bool use CountLabels(xs, true, false); for any other rule use
// Counter.
//
// It returns an error if a label can never match (it contains a floating-point NaN, or, for a type
// containing interfaces, a value that cannot be compared with ==), if positive and negative are equal,
// or naming the index and value of the first element that equals neither label (NaN and incomparable
// elements included). An empty xs gives zero Counts, which Test rejects.
func CountLabels[T comparable](xs []T, positive, negative T) (Counts, error) {
	for _, l := range [2]T{positive, negative} {
		if eq, ok := safeEqual(l, l); !ok || !eq {
			return Counts{}, fmt.Errorf("wwruns: label %v can never match (NaN or not comparable)", l)
		}
	}
	if eq, _ := safeEqual(positive, negative); eq {
		return Counts{}, fmt.Errorf("wwruns: positive and negative labels must differ (both %v)", positive)
	}
	// Both labels are comparable now, so comparing an element with them cannot panic: == panics only
	// when both sides hold the same incomparable dynamic type.
	var k Counter
	for i, v := range xs {
		switch v {
		case positive:
			k.Add(true)
		case negative:
			k.Add(false)
		default:
			return Counts{}, fmt.Errorf("wwruns: value %v at index %d is neither %v nor %v", v, i, positive, negative)
		}
	}
	return k.Counts(), nil
}

// safeEqual reports a == b, with ok = false instead of a panic when a and b hold incomparable dynamic
// values of the same type (only possible for types containing interfaces).
func safeEqual[T comparable](a, b T) (eq, ok bool) {
	defer func() {
		if recover() != nil {
			eq, ok = false, false
		}
	}()
	return a == b, true
}
