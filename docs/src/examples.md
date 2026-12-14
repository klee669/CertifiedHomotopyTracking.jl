# Examples Gallery

Each link opens the Julia source for the version of the manual you are
reading. The same files live under `examples/` in the checkout. Start
with [Getting Started](getting-started.md), then execute one expression
at a time with **Shift+Enter**. Use a fresh session between unrelated
examples, and rebuild the vertices before repeating a monodromy solve.

```@setup example_sources
using CertifiedHomotopyTracking
# Copy scripts and their companion data into Documenter's build directory.
# Keep examples/ as the single source, including for offline manuals.
root = joinpath(pkgdir(CertifiedHomotopyTracking), "examples")
for (dir, _, names) in walkdir(root)
    for name in names
        endswith(name, ".jl") || continue
        dest = joinpath("scripts", relpath(dir, root), name)
        mkpath(dirname(dest))
        cp(joinpath(dir, name), dest; force=true)
    end
end
```

## Start with one path

| Script | What to inspect |
|:---|:---|
| [First path](scripts/tracking/first_path.jl) | Two equations, one root. Compare the direct step count with the number of posteriori tubes. |
| [Trace and merging](scripts/tracking/trace.jl) | Hold the mesh fixed and compare `post.total_boxes` and `unmerged.total_boxes`. |
| [Approximate start](scripts/tracking/approximate_start.jl) | Compare the supplied point with the refined start. |
| [Complex coefficients](scripts/tracking/complex_coefficients.jl) and [rational coefficients](scripts/tracking/rational_coefficients.jl) | Inspect evaluation and exact coefficient inputs. |
| [Cubic](scripts/tracking/cubic.jl), [coupled system](scripts/tracking/coupled.jl) and [projective tracking](scripts/tracking/projective.jl) | Inspect direct tracking in projective coordinates. |
| [Variable denominator](scripts/tracking/rational_function.jl) | Compare both methods on the original rational expressions. |
| [Surface ED path](scripts/tracking/ed_charts.jl) | Four unknowns including the multiplier. Compare affine and projective tracking. |
| [Local boxes](scripts/varieties/local_boxes.jl) | Approximate a circle and a sphere near a seed, rather than tracking a path. |

![One boundary of a posteriori path](assets/rouche_detail.png)

For a closer look at a tube junction, follow the
[2D and 3D visualization examples](posteriori/visualization.md).

## Larger systems and scaling

These scripts start with **one** path. First-call compilation can dominate,
especially for the eight-variable Alt system. The optional loops in the
scaling scripts can be much more expensive than one solve.

| Script | Size and scope |
|:---|:---|
| [Univariate](scripts/complexity/univariate.jl) | A quadratic with a variable endpoint distance. |
| [Random dense](scripts/complexity/random_dense.jl) | Six quadratics by default, with a fixed random seed. |
| [Katsura](scripts/complexity/katsura.jl) | Six unknowns by default. The last five start coordinates give 32 sign choices. |
| [Dense quadratic](scripts/tracking/dense_quadratic.jl) and [dense rational](scripts/tracking/dense_rational.jl) | A five-variable polynomial system and a four-variable rational system. |
| [Alt's problem](scripts/mechanisms/alt.jl) | Eight equations, 120 coefficients. HC finds a start pair. Inspect `trace.status` before certifying. This is not a full fiber enumeration. |

## Monodromy and groups

Begin with [two quadratics](scripts/monodromy/two_quadratics.jl).
For each larger graph inspect `result.success` and the fiber sizes before
interpreting the [GAP group](monodromy/gap.md). More edges and more
solutions at each vertex usually mean more path transports.

| Family | Scripts and target fiber |
|:---|:---|
| Univariate | [Generic](scripts/univariate/generic.jl) (degree 3 to 8), [even](scripts/univariate/even.jl), [partially squared](scripts/univariate/squared.jl) and [palindromic](scripts/univariate/palindrome.jl) (degrees 4, 6 or 8). |
| Surface optimization | [ED critical points](scripts/irreducible_surface_optimization/surface_optimization.jl): start with one approximate point and seek eight sheets. |
| Camera geometry | [P3P](scripts/vision/p3p.jl): eight roots. [Five points](scripts/vision/five_point.jl): 20 roots on a four-vertex graph. |
| Lines on cubic surfaces | [Symmetric](scripts/lines/symmetric.jl), [Dolgachev type 4](scripts/lines/dolgachev_4.jl) and [type 6](scripts/lines/dolgachev_6.jl): 27 lines. |
| Belyi polynomial | [Mathieu](scripts/monodromy/mathieu.jl): two loops on 23 sheets. |

For standalone downloads place each accompanying file in a `data/`
subdirectory beside the corresponding script:
[five-point starts](scripts/vision/data/five_point_starts.jl),
[symmetric starts](scripts/lines/data/symmetric_starts.jl) and
[Mathieu starts](scripts/monodromy/data/mathieu_starts.jl).
The checkout already has this layout.
