# Section 7: one path, two CHT tubes

`Demo.lean` proves `Two.unique_path` for the homotopy in Section 7.
The sole certificate input is `two.wit`, a two-tube witness from the CHT
experiment at revision `a63d333`. The system and the starting point (1,1)
are part of the theorem. The proof runs independently of Julia.

## Check the proof

Use Lean 4.29.0 with the Mathlib revision pinned in `lakefile.toml`.
From this directory, run

    lake update
    lake exe cache get
    lake build Guarded CompactInput
    lake env lean -j1 -o .lake/build/lib/lean/Reconstruct.olean ./Reconstruct.lean
    lake env lean -j1 ./Demo.lean

Compare the last command's output with [Demo.log](Demo.log). The explicit
reconstruction step rereads `two.wit` even if only that data file changed.

The input is 346 bytes, SHA-256
`9e04573aac9bd0c48583296f32bba6fa7c348d5e93ad163427d13eaf6593301d`.
It is a historical example, not one of the 6,664 Section 5.7 files.

## What Lean checks

For every real t in [0,1], the path solves

    x^2 - 1 + i(y-1)/2 - t/16 = 0,
    y^2 - 1 + (x-1)/2 - it/16 = 0.

Each coordinate lies in a disk of radius approximately 2.0002e-8 about
the corresponding cubic predictor. The local parameters are 2t and 2t-1.
Both tube conditions apply at t = 1/2. Uniqueness is relative to these tubes.

* `CompactInput.lean` decodes the archived layout for this example. It
  checks the prescribed times and degrees, and reads the three node boxes
  and two tube radii. The input adapter runs during elaboration.
* `Reconstruct.lean` computes endpoint tangents and cubic Hermite predictors.
  It interpolates the approximate inverse Jacobians at local parameters
  0, 1/2 and 1 to obtain quadratic preconditioners. All coefficients are
  computed in Lean on a grid with denominator 2^272.
* `Demo.lean` uses `decide +kernel` to check the resulting coefficient
  inequalities and endpoint inclusions by exact integer arithmetic.
  The proof does not assume that the coefficients match a Julia run.
* `System.lean` and `Tube.lean` use the bounds to prove uniform convergence
  of fixed-point iterates and uniqueness in each tube. `Guarded.lean`
  joins the paths at the unique root in the common node box.

The decoder and reconstruction formulas are specific to this homotopy
and the archived certificate format. The serialized tube radius is
`2.0002000000000003e-8`; the adapter recovers the corresponding binary64
value using integer arithmetic. The kernel checks the resulting mathematical
statement, not the provenance of the bytes or the adapter implementation.
No separate polynomial coefficient file, Julia executable or multivariate
Rouche theorem is required. This is not a formalization of the Julia
Bernstein evaluator.
