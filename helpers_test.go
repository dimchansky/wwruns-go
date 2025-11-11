package wwruns

// countBools counts a []bool with Counter (true in N1).
func countBools(b []bool) Counts {
	var k Counter
	for _, v := range b {
		k.Add(v)
	}
	return k.Counts()
}

// runSeq runs the test on the counts of a []bool sequence.
func runSeq(b []bool, opts ...Option) (Result, error) { return Test(countBools(b), opts...) }

// exactNoErr is computeExactMethod for callers that cannot hit its error (it panics instead).
func exactNoErr(n1, n2, N, runs int, E, Var, alpha float64, midP bool, path exactPath) Result {
	res, err := computeExactMethod(n1, n2, N, runs, E, Var, alpha, midP, path)
	if err != nil {
		panic(err)
	}
	return res
}
