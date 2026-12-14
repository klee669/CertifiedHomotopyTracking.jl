# Changelog

## 2.0.1

### Fixed

- Preserve the real and imaginary parts of symbolic complex coefficients
  separately until ball conversion. In particular, a floating-point part no
  longer forces a large integer or a rational in the other part to Float64.
  This cannot recover digits lost before constructing the symbolic input.
- Restrict node evaluator rewrites to recognized Symbolics array layouts and
  scalar operations. Unrecognized expressions keep their original evaluator.
- Reject invalid Krawczyk thresholds and radii instead of accepting a
  noncontracting test. Root matching cannot shrink its comparison box
  below the size required to enclose both inputs.
- Check custom monodromy graphs before transport. Pre-filled or shared
  correspondence tables and edges outside the supplied vertex list now
  raise `ArgumentError`. Rebuild the edges with `build_edges` for each solve.

### Maintenance

- Remove unused direct dependencies on IntervalArithmetic and IntervalBoxes.
  The public re-exports and v1 certificate format are unchanged.

## 2.0.0

This is a breaking release. See [Migrating from 1.x](docs/src/migration.md)
for replacement calls and changes in what a successful result certifies.

### Changed

- `track_path` validates direct Taylor steps with Krawczyk tests. Adaptive
  precision starts at 53 bits and is capped at 1024 bits by default.
- `certify_posteriori` certifies a numerical trace with connected Rouché
  tubes. The default checks all trace nodes and tries to merge intervals.
  An unsuccessful path has no certified target.
- `solve_monodromy` uses a posteriori transport by default. Select
  `method=:direct` for direct tracking. Vertices store isolated roots.
- Path results expose `statistics`, numerical solutions and certified
  endpoint enclosures separately. Projective success need not imply
  that an affine enclosure is available.
- The former engines and historical examples are archived under `legacy/`,
  outside the package module.

### Added

- Native numeric starts, reusable trackers and certifiers, polynomial
  specialization with higher time powers, and experimental rational circuits.
- Optional lazy node certification, parallel blocks on long traces,
  projective retry for polynomials and independent replay of saved affine
  polynomial path witnesses.
- Interactive progress displays, TikZ projections of moving tubes,
  a script gallery and a troubleshooting guide.

The v1 witness file format is a certificate format, not the package version.
