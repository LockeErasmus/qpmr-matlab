# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [1.0.1] - 2026-12-18

### Added

- "How to cite?" section in README with a BibTeX entry for the QPmR V3 article.
- `VERSION` constant in `QPmR.m`, logged at start in verbose mode.
- `examples/example13_polynomial.m`: polynomial with automatic region selection, validated against MATLAB `roots`.

### Fixed

- Polynomial input (a single delay) no longer fails. With `Region = []` the region
  is set from the Cauchy bound, and the spectrum distribution diagram is the single
  point `(0, degree)` ([#1](https://github.com/LockeErasmus/qpmr-matlab/issues/1)).

## [1.0.0] - 2026-12-18

Initial release, corresponding to the version presented in the
[QPmR V3 article](https://doi.org/10.1016/j.jocs.2026.103023).

[Unreleased]: https://github.com/LockeErasmus/qpmr-matlab/compare/v1.0.1...HEAD
[1.0.1]: https://github.com/LockeErasmus/qpmr-matlab/compare/v1.0.0...v1.0.1
[1.0.0]: https://github.com/LockeErasmus/qpmr-matlab/releases/tag/v1.0.0
