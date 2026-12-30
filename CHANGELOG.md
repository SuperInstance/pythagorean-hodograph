# Changelog

All notable changes to `pythagorean-hodograph` are recorded here.
The format follows [Keep a Changelog](https://keepachangelog.com/);
the crate follows [Semantic Versioning](https://semver.org/).

Releases before 0.2.1 are not recorded here: the published 0.2.0
tarball carried only `change.diff`.

## 0.2.1

### Added

- `exact::has_rational_preimage` — a predicate for the question the
  reconstruction actually asks ("is there a pre-image in ℚ(i)[ξ]?"),
  answerable without constructing anything. It mirrors
  `from_control_points_exact` exactly: true iff that reconstruction
  would succeed.
- `exact::cx_sqrt_exists_exact` — whether a value has an exact
  square root in ℚ(i), the condition the reconstruction needs of the
  leading hodograph coefficient.
- `tests/ob05_findings.rs` — named repro tests for both findings
  fixed in this release.

### Changed

- The `NoPreimage` condition is now stated precisely, next to both
  `from_control_points_exact` constructors: the reconstruction needs
  the *hodograph* to be the square of a polynomial over ℚ(i), so the
  leading hodograph coefficient must be an exact square in ℚ(i). A
  curve that fails this is still PH — and, if the speed is rational,
  still has a rational arc length and a rational planar offset (the
  offset `r + d·perp(r′)/σ` is invariant under a uniform scaling of
  the curve). `NoPreimage` is an API boundary, not a verdict on the
  curve.
- `PhVerdict::rational_speed` documents what it answers (the speed)
  and what it does not (the pre-image), and points at
  `has_rational_preimage`.
- README: refreshed for 0.2. It pinned `pythagorean-hodograph =
  "0.1"`, announced "no offsets yet (v0.2)", and did not say that
  the exact verifier accepts cubic and quintic control points only.
  It now lists the shipped features (offsets, exact planar
  reconstruction, feedrate planning, the feature flags) and states the
  honest limits (float-only Hermite solves, the `NoPreimage`
  condition, the verifier's degree scope, the cusp panic in
  `RationalBezier2::point`).

### Fixed

- ob-05 F5 — the public predicate and the only reconstruction route
  told a CAD user opposite stories about a half-scaled PH cubic: it
  verified as PH with a rational speed, while
  `from_control_points_exact` refused with `NoPreimage`. No
  existing behaviour changed; the crate now says which question each
  answer is about.
- ob-05 F6 — the README described the 0.1 API (see above).

### Fixed (build gates)

The published 0.2.0 source did not pass `cargo clippy --all-targets
-- -D warnings` on clippy 1.99 (14 findings across the crate) nor
`cargo doc` with `-D warnings` (two broken intra-doc links).
0.2.1 fixes all of them, and none of the fixes changes a result:

- `curve.rs`: two identical branch bodies merged into one condition.
- `planar.rs`: a negated partial comparison and an index loop
  rewritten (same values, same NaN handling).
- `spatial.rs`: two Gauss–Legendre literals with a redundant
  trailing zero.
- `exact.rs`, `rational.rs`: a hand-written `Option::map` and an
  assign-op written longhand.
- `feedrate.rs`: four negated partial comparisons and two index
  loops rewritten (same values, same NaN handling).
- `lib.rs`, `exact.rs`: intra-doc links to feature-gated modules
  and an unescaped `ℚ[t]` in a doc comment.

### Compatibility

- No public signature changed and no existing behaviour changed:
  both new items are new functions, and every existing item keeps
  its signature, its semantics and its results.
