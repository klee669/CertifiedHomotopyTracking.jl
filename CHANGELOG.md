# Changelog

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
