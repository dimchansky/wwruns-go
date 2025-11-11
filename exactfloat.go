package wwruns

import (
	"math"
	"math/big"
	"strconv"
)

// Floating-point evaluation of the exact runs distribution for large samples.
//
// With a = n1−1, b = n2−1 and B_j = C(a, j)·C(b, j) for j = 0..min(a, b), the counts of
// forEachRunCount are
//
//	f(2j+2) = 2·B_j,   f(2j+3) = B_j·(a+b−2j)/(j+1),   B_{j+1}/B_j = (a−j)(b−j)/(j+1)².
//
// B_j is log-concave in j (its ratio decreases), so it is unimodal. exactTailsFloat works in
// double-double arithmetic (an unevaluated sum hi+lo of two float64, about 106 significant bits) with
// a separate binary exponent, so nothing overflows or underflows:
//
//  1. Pass 1 walks outward from j near the mean, multiplying by the ratio, and stops in each direction
//     once B_j falls below 2^-floatCutoff of the largest B_j seen; it sums all walked terms (the total)
//     and keeps B at both ends of the walked range. The neglected mass is below N²·2^-floatCutoff of
//     the total, far below any tail compared with α/2 ≥ floatMinAlpha/2. The probabilities are
//     normalised by this total, so the unknown factor C(N, n1) cancels.
//  2. Pass 2 walks up from the lower end and accumulates P(R ≤ r), which decides L and gives the lower
//     tails at the observed run count; pass 3 walks down from the upper end for U and the upper tails.
//     Nothing is stored, so memory is O(1).
//
// Error bound. The ratio's numerator and denominator are exact double-double products of integers
// below 2^53 (TwoProd); the division is a variant of DWDivDW2 (Joldes, Muller & Popescu 2017, ≤ 15u²
// + 56u³) using DWTimesFP3 for the product, and the multiplication is DWTimesDW3 (≈ 4–5u²), with
// u = 2^-53 (even a few u² of uncertainty in these constants is covered by the slack below); scaling by powers of two is
// exact (or underflows below 2^-1074 of the scale, negligible here). A weight is reached by at most
// 2·steps multiplications, an odd term adds one more division and multiplication, and each accurate
// addition of positive values (AccurateDWPlusDW) adds ≤ 3u². A cumulative tail compared with
// (α/2)·total therefore has relative error well below 2^-106·128·(2·steps + terms + 16), plus 1e-30 of
// slack; α/2 itself is the exact double-double of the shortest-decimal rational that the integer path
// uses. Every comparison that decides L or U (the tails at L and L+1, or at rMin for the sentinel 1; at
// U and U−1, or at rMax for N+2) must clear this bound, otherwise the result is not ok and the caller
// falls back to integers. So L, U, Reject and Why always equal those of exactTails; PValue, rounded
// from double-double, has relative error ≤ 1e-15 while it is at least about 1e-300 (smaller tails may
// be subnormal or 0).
//
// Work is O(steps): about 40·σ steps per pass for σ = √Var[R] (2^-1100 ≈ e^-762 is reached roughly
// 20 standard deviations from the mode on each side).
const (
	floatCutoff   = 1100   // stop the walk below 2^-floatCutoff of the running maximum
	floatMinAlpha = 1e-200 // smaller α always takes the integer path
)

// dd is a double-double number hi + lo with |lo| ≤ ulp(hi)/2.
type dd struct{ hi, lo float64 }

// twoSum returns s + e = a + b exactly (Knuth).
func twoSum(a, b float64) (s, e float64) {
	s = a + b
	bb := s - a
	e = (a - (s - bb)) + (b - bb)
	return s, e
}

// fastTwoSum returns s + e = a + b exactly when |a| ≥ |b| or a = 0 (Dekker).
func fastTwoSum(a, b float64) (s, e float64) {
	s = a + b
	e = b - (s - a)
	return s, e
}

// twoProd returns p + e = a·b exactly. The conversion prevents the compiler from fusing a*b.
func twoProd(a, b float64) (p, e float64) {
	p = float64(a * b)
	e = math.FMA(a, b, -p)
	return p, e
}

// ddFromProd returns x·y exactly for integers 0 ≤ x, y < 2^53.
func ddFromProd(x, y int) dd {
	p, e := twoProd(float64(x), float64(y))
	return dd{p, e}
}

// ddAdd is AccurateDWPlusDW (relative error ≤ 3u² + 13u³ for operands of equal sign).
func ddAdd(x, y dd) dd {
	sh, sl := twoSum(x.hi, y.hi)
	th, tl := twoSum(x.lo, y.lo)
	c := sl + th
	vh, vl := fastTwoSum(sh, c)
	w := tl + vl
	zh, zl := fastTwoSum(vh, w)
	return dd{zh, zl}
}

// ddSub returns x − y; it is used only for comparisons.
func ddSub(x, y dd) dd { return ddAdd(x, dd{-y.hi, -y.lo}) }

// ddMul is DWTimesDW3 (relative error ≤ 4u²).
func ddMul(x, y dd) dd {
	ch, cl1 := twoProd(x.hi, y.hi)
	tl0 := float64(x.lo * y.lo)
	tl1 := math.FMA(x.hi, y.lo, tl0)
	cl2 := math.FMA(x.lo, y.hi, tl1)
	cl3 := cl1 + cl2
	zh, zl := fastTwoSum(ch, cl3)
	return dd{zh, zl}
}

// ddMulFloat is DWTimesFP3 (relative error ≤ 2u²).
func ddMulFloat(x dd, y float64) dd {
	ch, cl1 := twoProd(x.hi, y)
	cl3 := math.FMA(x.lo, y, cl1)
	zh, zl := fastTwoSum(ch, cl3)
	return dd{zh, zl}
}

// ddDiv is DWDivDW2 (relative error ≤ 15u² + 56u³).
func ddDiv(x, y dd) dd {
	th := x.hi / y.hi
	r := ddMulFloat(y, th)
	ph, pl := twoSum(x.hi, -r.hi)
	dl := x.lo - r.lo
	d := ph + (pl + dl)
	tl := d / y.hi
	zh, zl := fastTwoSum(th, tl)
	return dd{zh, zl}
}

// ldexp scales x by 2^k.
func (x dd) ldexp(k int) dd { return dd{math.Ldexp(x.hi, k), math.Ldexp(x.lo, k)} }

// sdd is v·2^e with v.hi in [0.5, 1) (or v = 0).
type sdd struct {
	v dd
	e int
}

func normSDD(v dd, e int) sdd {
	if v.hi == 0 {
		return sdd{}
	}
	m, k := math.Frexp(v.hi)
	return sdd{dd{m, math.Ldexp(v.lo, -k)}, e + k}
}

func (s sdd) mul(r dd) sdd { return normSDD(ddMul(s.v, r), s.e) }

// at returns s scaled to the common exponent E (exact unless it underflows).
func (s sdd) at(E int) dd { return s.v.ldexp(s.e - E) }

// accumulator sums positive sdd values, rescaling when a larger exponent arrives.
type accumulator struct {
	v dd
	e int
}

func (a *accumulator) add(t sdd) {
	if t.v.hi == 0 {
		return
	}
	if a.v.hi == 0 {
		a.v, a.e = t.v, t.e
		return
	}
	if t.e > a.e {
		a.v, a.e = a.v.ldexp(a.e-t.e), t.e
	}
	a.v = ddAdd(a.v, t.at(a.e))
}

// exactFloat is the float counterpart of exactStats: tail probabilities at the observed run count and
// the critical bounds.
type exactFloat struct {
	le, ge   float64 // P(R ≤ runs), P(R ≥ runs)
	ltStrict float64 // P(R < runs)
	gtStrict float64 // P(R > runs)
	tailLeGe int     // sign of P(R ≤ runs) − P(R ≥ runs) (0 if equal to double-double precision)
	L, U     int
}

// alphaRational returns alpha as the rational of its shortest decimal form (0.05 is exactly 1/20),
// the same value the integer path uses.
func alphaRational(alpha float64) *big.Rat {
	r, ok := new(big.Rat).SetString(strconv.FormatFloat(alpha, 'g', -1, 64))
	if !ok {
		r = new(big.Rat).SetFloat64(alpha)
	}
	return r
}

// exactTailsFloat evaluates the exact method in double-double arithmetic (see above). runs must be a
// possible run count. ok is false when a decisive comparison is within the error bound or alpha is
// below floatMinAlpha; the caller must then use exactTails.
func exactTailsFloat(n1, n2, runs int, alpha float64) (exactFloat, bool) {
	if !(alpha >= floatMinAlpha) {
		return exactFloat{}, false
	}
	return exactTailsHalf(n1, n2, runs, new(big.Rat).Quo(alphaRational(alpha), big.NewRat(2, 1)))
}

// exactTailsHalf is exactTailsFloat with the threshold α/2 given as an exact rational (tests use it to
// construct exact ties).
func exactTailsHalf(n1, n2, runs int, halfRat *big.Rat) (exactFloat, bool) {
	if n1 <= 0 || n2 <= 0 {
		panic("exactTailsFloat requires n1, n2 >= 1")
	}
	N := n1 + n2
	rMin, rMax := runsSupport(n1, n2)
	if runs < rMin || runs > rMax {
		panic("exactTailsFloat: runs outside the possible run counts")
	}
	hh, _ := halfRat.Float64()
	hl, _ := new(big.Rat).Sub(halfRat, new(big.Rat).SetFloat64(hh)).Float64()
	half := dd{hh, hl}

	a, b := n1-1, n2-1
	jMax := min(a, b)
	up := func(j int) dd { // B_{j+1}/B_j
		return ddDiv(ddFromProd(a-j, b-j), ddFromProd(j+1, j+1))
	}
	down := func(j int) dd { // B_{j−1}/B_j
		return ddDiv(ddFromProd(j, j), ddFromProd(a-j+1, b-j+1))
	}
	// terms emits f(2j+2) = 2·B_j and, when it is a possible run count, f(2j+3), in ascending order.
	terms := func(j int, B sdd, emit func(r int, t sdd)) {
		even := B
		if B.v.hi != 0 {
			even.e++ // ×2, exact
		}
		emit(2*j+2, even)
		if r := 2*j + 3; r <= rMax {
			odd := sdd{}
			if k := a + b - 2*j; k > 0 {
				odd = B.mul(ddDiv(dd{float64(k), 0}, dd{float64(j + 1), 0}))
			}
			emit(r, odd)
		}
	}

	// Pass 1: walk outward from the anchor, find the range and the total.
	E, _ := computeExpectedAndVariance(n1, n2, N)
	j0 := max(0, min(int(math.Round((E-2.5)/2)), jMax))
	var total accumulator
	addTerms := func(j int, B sdd) { terms(j, B, func(_ int, t sdd) { total.add(t) }) }
	B0 := sdd{dd{0.5, 0}, 1}
	maxE := B0.e
	steps := 0
	addTerms(j0, B0)
	hiB, jHi := B0, j0
	for j := j0; j < jMax; j++ {
		hiB = hiB.mul(up(j))
		jHi = j + 1
		steps++
		maxE = max(maxE, hiB.e)
		addTerms(jHi, hiB)
		if hiB.e < maxE-floatCutoff {
			break
		}
	}
	loB, jLo := B0, j0
	for j := j0; j > 0; j-- {
		loB = loB.mul(down(j))
		jLo = j - 1
		steps++
		maxE = max(maxE, loB.e)
		addTerms(jLo, loB)
		if loB.e < maxE-floatCutoff {
			break
		}
	}
	rLo := 2*jLo + 2
	rHi := min(2*jHi+3, rMax)
	n := rHi - rLo + 1
	scale := total.e
	tot := total.v
	H := ddMul(half, tot) // cumulative counts are compared with (α/2)·total

	tau := 1e-30 + 0x1p-106*128*float64(2*steps+n+16)
	near := func(x dd) bool {
		d := ddSub(x, H)
		return math.Abs(d.hi) <= tau*math.Max(math.Abs(x.hi), math.Abs(H.hi))
	}
	leq := func(x dd) bool { return ddSub(x, H).hi <= 0 }

	var res exactFloat
	var le, lt, ge, gt dd
	ok := true

	// Pass 2: ascending, P(R ≤ r).
	res.L = 1
	var S dd
	lowerDone := false
	emitLow := func(r int, t sdd) {
		prev := S
		S = ddAdd(S, t.at(scale))
		if !lowerDone {
			if leq(S) {
				res.L = r
			} else {
				lowerDone = true
				if near(S) || (res.L != 1 && near(prev)) {
					ok = false
				}
				if res.L == 1 && r != rMin {
					ok = false // the first walked term exceeds α/2 away from the edge: cannot happen
				}
			}
		}
		if r == runs {
			le, lt = S, prev
		}
	}
	B := loB
	for j := jLo; j <= jHi; j++ {
		if j > jLo {
			B = B.mul(up(j - 1))
		}
		terms(j, B, emitLow)
	}
	if !lowerDone {
		ok = false
	}

	// Pass 3: descending, P(R ≥ r).
	res.U = N + 2
	var G dd
	upperDone := false
	emitHigh := func(r int, t sdd) {
		prev := G
		G = ddAdd(G, t.at(scale))
		if !upperDone {
			if leq(G) {
				res.U = r
			} else {
				upperDone = true
				if near(G) || (res.U != N+2 && near(prev)) {
					ok = false
				}
				if res.U == N+2 && r != rMax {
					ok = false
				}
			}
		}
		if r == runs {
			ge, gt = G, prev
		}
	}
	B = hiB
	for j := jHi; j >= jLo; j-- {
		if j < jHi {
			B = B.mul(down(j + 1))
		}
		// Descending order: the odd term 2j+3 before the even term 2j+2.
		var evenT, oddT sdd
		oddR := 0
		terms(j, B, func(r int, t sdd) {
			if r%2 == 0 {
				evenT = t
			} else {
				oddR, oddT = r, t
			}
		})
		if oddR != 0 {
			emitHigh(oddR, oddT)
		}
		emitHigh(2*j+2, evenT)
	}
	if !upperDone {
		ok = false
	}
	if !ok {
		return exactFloat{}, false
	}

	// Tails at the observed run count; outside the walked region they are below float64 range.
	switch {
	case runs < rLo:
		res.le, res.ltStrict, res.ge, res.gtStrict, res.tailLeGe = 0, 0, 1, 1, -1
	case runs > rHi:
		res.le, res.ltStrict, res.ge, res.gtStrict, res.tailLeGe = 1, 1, 0, 0, +1
	default:
		prob := func(x dd) float64 { return ddDiv(x, tot).hi }
		res.le, res.ltStrict, res.ge, res.gtStrict = prob(le), prob(lt), prob(ge), prob(gt)
		switch d := ddSub(le, ge); {
		case d.hi < 0:
			res.tailLeGe = -1
		case d.hi > 0:
			res.tailLeGe = +1
		}
	}
	return res, true
}
