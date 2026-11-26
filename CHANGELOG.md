# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses
[Semantic Versioning](https://semver.org/).

## [Unreleased]

## [0.1.0] - 2026-11-26

First release.

### Added

- `Test(Counts, ...Option)`: the two-sided Wald–Wolfowitz runs test on the sufficient statistics
  `Counts{N1, N2, Runs}`, up to N = 2^53.
- `Counter` (one pass, constant memory, any source), `CountLabels`, `CountAboveBelow`,
  `CountAboveBelowMedian`.
- Exact method by default: integer arithmetic for small samples, double-double arithmetic with exact
  decisions for large ones; the normal approximation only for σ > 10⁵ or on request (`WithMethod`).
- Options `WithAlpha`, `WithMidP`, `WithContinuityCorrection`, `WithMethod`.
- `Result.Interpretation`, `Result.CanDetect`, `Result.Summary`, one-line `Result.String`.
- Sentinel errors `ErrInvalidCounts` and `ErrTooExpensive` (match with `errors.Is`); every error
  message starts with `wwruns:`.
- `MethodUnknown` as the zero value of `Method`: a zero `Result` reports that no test was run.
- Validation against brute force, an independent big-integer reference, Swed & Eisenhart (1943)
  Table II, the NIST e-Handbook, and values published by Octave, SPSS and Julia.

[Unreleased]: https://github.com/dimchansky/wwruns-go/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/dimchansky/wwruns-go/releases/tag/v0.1.0
