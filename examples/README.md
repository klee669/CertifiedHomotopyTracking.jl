# Interactive examples

Start Julia with `julia --project=.` at the repository root, or select this
project in the Julia extension for VS Code. On a fresh installation, run
`import Pkg; Pkg.instantiate()` once.

Open a script and use **Shift+Enter** on each expression in order. Select a
whole expression for a multiline system, matrix or comprehension. The final
expressions in each section are for inspection in the REPL. Running the whole
file with `include` works too, but it won't display each intermediate value.
Start a new REPL between unrelated examples to avoid reusing variable names.

## Start here

1. [First path](tracking/first_path.jl): use `pt = [1, -1]`, compare
   `track_path` and `certify_posteriori`, and inspect the certified endpoint.
2. [Numerical trace](tracking/trace.jl): collect one trace and compare
   certification with and without merging its intervals.
3. [Two quadratics](monodromy/two_quadratics.jl): follow a parameter loop and
   inspect the induced permutations.
4. [Distance to a surface](irreducible_surface_optimization/surface_optimization.jl):
   start with one approximate point and inspect the eight sheets, edge
   correspondences and GAP group.

## More examples

| Topic | Scripts |
| --- | --- |
| Basic paths | [Cubic](tracking/cubic.jl), [coupled system](tracking/coupled.jl), [approximate start](tracking/approximate_start.jl) |
| Coefficients and division | [Complex coefficients and Jacobian](tracking/complex_coefficients.jl), [rational coefficients](tracking/rational_coefficients.jl), [variable denominator](tracking/rational_function.jl) |
| Dense systems | [Quadratic](tracking/dense_quadratic.jl), [rational](tracking/dense_rational.jl) |
| Charts | [Projective tracking](tracking/projective.jl), [surface ED path](tracking/ed_charts.jl) |
| Scaling | [Univariate](complexity/univariate.jl), [random dense](complexity/random_dense.jl), [Katsura](complexity/katsura.jl) |
| Univariate monodromy | [Generic](univariate/generic.jl) (degrees 3 through 8), [even](univariate/even.jl), [partially squared](univariate/squared.jl), [palindromic](univariate/palindrome.jl) (degrees 4, 6 and 8) |
| Lines on cubics | [Symmetric](lines/symmetric.jl), [Dolgachev type 4](lines/dolgachev_4.jl), [type 6](lines/dolgachev_6.jl) |
| Other groups | [Mathieu](monodromy/mathieu.jl) |
| Camera geometry | [P3P](vision/p3p.jl), [five points](vision/five_point.jl) |
| Mechanisms | [One path for Alt's problem](mechanisms/alt.jl) |
| Local variety approximation | [Circle and sphere](varieties/local_boxes.jl) |

The five-point example starts with 20 solutions and varies all 20 image
coordinates along the edges of a four-vertex graph. An optional [group
check](../test/five_point.jl) compares the resulting permutation group with
the archived one up to relabeling. The two Dolgachev examples use complex return
edges, not the real-axis segments in the archive. The Alt script certifies
one path, not a complete fiber. The scaling examples start with one root;
full-fiber sweeps are optional.

For monodromy, recreate `vertices` before solving again: the solver fills
the fibers in place. Check `result.success` and the fiber sizes before
interpreting permutations. Certified loops generate a subgroup; proving
that it is the full monodromy group can require a separate argument.
Files under `data/` supply starting points, not additional examples.

The [original scripts and results](../legacy/examples/) are preserved for
reference. The new examples do not require loading legacy code. Optional
checks live in [test/examples.jl](../test/examples.jl); e.g. run
`julia --project=. test/examples.jl examples/tracking/first_path.jl` to
check just the first script. Running that test without arguments includes
the expensive cases and all listed univariate degrees.
