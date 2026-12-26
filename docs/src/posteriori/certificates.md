# Certificates and Replay

Use a saved witness to check **one connected affine polynomial path**
without regenerating the numerical trace. A file is not a proof by itself:
give the verifier the intended equations, specialization and starting
approximation independently. A direct tracking result, projective chain
or rational circuit result cannot be saved in this format.

## Generate and verify

For a `PolynomialInput`, `degree` counts only the spatial variables.
`time_degree` is the highest time exponent after parameter specialization.
For example, an edge with `a(t)` and `b(t)` linear in time can have
`time_degree == 6` when an equation contains `a^3*b^3`. The shift retains
the full powers of `T(v)`; no high-order terms in time are discarded.

Choose `certification_chart=:affine` to keep the result exportable.

```@example polynomial_replay
using CertifiedHomotopyTracking
@variables x t
problem = CircuitInput(compile_homotopy([x^2-1-t], [x], t); precision=128)
@assert problem isa PolynomialInput
start = [1]
path = certify_posteriori(problem, start; certification_chart=:affine)
@assert path.success
save_certificate(path, "path.wit")

# A separate process needs just the problem, start and file.
check = verify_certificate(problem, start, "path.wit")
@assert check.success
check.tubes, check.links, check.max_q, check.endpoint_region
```

The caller supplies the trusted system and start approximation, not a function
loaded from the file. Use the same precision or higher. The first isolated
box must contain the specified start. Lazy paths save only tube boundaries.
Eager paths also save interior nodes unless `include_interior=false`.
Both formats verify the connected path from time zero to one. Only the
all-node format checks the listed interior boxes. Neither authenticates an external HC trace.

## Many starts

Use `certified_paths` to reuse a single plan. Each iteration computes one
path, including its numerical trace. Save the witness before advancing;
`collect` would keep every trace and candidate history in memory.

```@example polynomial_replay
starts = ([1], [-1])
plan = prepare_certifier(problem)
paths = certified_paths(plan, starts; certification_chart=:affine)
for (i, result) in enumerate(paths)
    result.success || error("Path $i failed: $(result.status)")
    save_certificate(result, "path-$i.wit")
end
```

For existing files use `verify_certificates` instead. Pair each filename
with its independently supplied start. Each file is opened and closed
within one iteration, even if the loop stops early.

```@example polynomial_replay
jobs = ((x0, "path-$i.wit") for (i, x0) in enumerate(starts))
for (i, check) in enumerate(verify_certificates(problem, jobs))
    check.success || error("Path $i failed: $(check.status)")
    println(i, ": ", check.tubes, " tubes")
end
```

This reads one tube at a time, including any interior nodes listed for that
tube. The same mode for a single file is
`verify_certificate(problem, start, "path.wit"; streaming=true)`.
The checker may stop at the first failure, but never accepts a prefix.
For a successful path it checks the complete chain and the end of the file.
Iteration checks only the requested paths. It does not check that the starts
are distinct or exhaust the start fiber.

## Which nodes are checked?

The default `node_policy=:lazy` certifies candidate boundaries. To require
all refined HC nodes to belong to the chain, reuse the trace in eager mode:

```@example polynomial_replay
eager = certify_posteriori(problem, start; trace=path.hc_trace, node_policy=:eager,
                           certification_chart=:affine)
@assert eager.success
save_certificate(eager, "allnodes.wit")
@assert verify_certificate(problem, start, "allnodes.wit").success
path.certified_hc_nodes, eager.certified_hc_nodes
```

Lazy mode still certifies the start, each boundary and the entire path.
An intermediate HC point on a different branch can go unnoticed if it is
skipped. Only candidate endpoints are refined, once per trace index,
including candidates subsequently rejected. Their number is
`certified_hc_nodes`; new certified midpoints count separately as
`counts.splits`. Only accepted boundaries are saved. Explicitly requesting
`include_interior=true` on a lazy result is an error.

## What the verifier recomputes

Both versions store rational times, exact dyadic center proposals, node
half-widths, inverse interpolation degrees and tube radii. The checker
recomputes the node tests, interpolation, polynomial substitution and
Bernstein bounds. It does not run HC, use the optimized node evaluator or
generation caches, or search for radii.

Version 2 (the default) also records the higher-order columns that the
generator expanded explicitly. Each tube record ends with their count
and one spatial exponent vector per column. The verifier expands orders
zero through two and the listed columns. It independently bounds every
remaining term by bounding its factors before summation. The list is a
hint, not a set of terms to accept or ignore. No numerical bound from
the generator is trusted.

Version 1 files still use full expansion. To export for an older reader,
use `save_certificate(path, "legacy.wit"; version=1)`. This can change
the outcome: after cancellation, the Bernstein bound at the lower degree
of the sum can be larger than the sum of the bounds on the factors.
Neither version guarantees that every valid tube passes at a given precision.

Replay is independent of the **search**, not of the input compiler or
arithmetic. Both paths rely on the supplied system's original compiled
evaluators for the equations and derivatives, and on Nemo/FLINT ball
arithmetic. Replay cannot detect a mistake shared by those evaluators,
such as a coefficient rounded before compilation. A failed check can mean
insufficient precision or an inconclusive bound; it does not establish
nonexistence.

Use `check.success` before inspecting the endpoint. On failure,
`check.status` describes the unresolved test and `check.failed_tube`
identifies the tube when available. See [Troubleshooting](../troubleshooting.md).
`load_certificate` parses a witness; only `verify_certificate` checks it.

```@docs
PolynomialInput
TubePlan
save_certificate
load_certificate
verify_certificate
certified_paths
verify_certificates
```
