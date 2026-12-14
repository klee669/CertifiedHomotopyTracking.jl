# Getting Started

Use Julia 1.11 or later in the 1.x series. Choose **one** environment
before loading the package. The examples here use the API of the source
tree that built this manual.

## Install or select a checkout

For a registered release, run this once in your Julia project:

```julia
import Pkg
Pkg.add("CertifiedHomotopyTracking")
```

For development, or if the release lacks an API shown here, use the
matching checkout instead. From the folder containing `Project.toml`,
start Julia with `julia --project=.`. In that REPL run:

```julia
import Pkg
Pkg.instantiate()   # once, and after dependency changes
using CertifiedHomotopyTracking
```

In **VS Code**, open the repository folder, select its Julia environment
and start the Julia REPL. Alternatively, in a fresh REPL run
`import Pkg; Pkg.activate("/path/to/CertifiedHomotopyTracking.jl")` before
loading the package. Use **Shift+Enter** on one expression at a time;
select the entire expression for a multiline call. Check the active project
and the file Julia actually loaded:

```julia
using CertifiedHomotopyTracking
Base.active_project()
pathof(CertifiedHomotopyTracking)
Threads.nthreads()
```

For a checkout the second path should point into its `src/` directory.
Changing environments does not replace code already loaded in a session.
Use **Julia: Restart REPL** after switching copies.

## First certified path

The positive solution of `x^2 = 1 + t` starts at 1 and ends at the square
root of 2. Here are two ways to enclose that same endpoint.

```@repl first_path
using CertifiedHomotopyTracking
@variables x t;
H = compile_homotopy([x^2 - 1 - t], [x], t);
pt = [1];
direct = track_path(H, pt);
post = certify_posteriori(H, pt);
direct.status, post.status
success(direct) && success(post)
solution(post)
certified_region(post)
direct.accepted_steps, post.original_segments, post.total_boxes
```

```@setup first_path
@assert success(direct) && success(post) && all(post.links)
@assert all(Nemo.overlaps.(certified_region(direct), certified_region(post)))
@assert real(only(certified_region(post))) > 0
@assert Nemo.contains(only(certified_region(post))^2, 2)
```

The three counts describe different work: validated direct steps, numerical
HC intervals and accepted tubes. `solution` gives a floating-point
approximation. Keep `certified_region` for subsequent interval calculations.
A failed path has no certified target; see [Troubleshooting](troubleshooting.md).

To use a system with two variables, try [Quick Start](index.md#Quick-Start).
For a starting system `G` and target `F` the argument order is
`straight_line_homotopy(F, G, vars)`. Give `gamma` explicitly to reproduce
the same homotopy.

## First call and repeated work

Julia may compile the system, Jacobian and tracker on their first use.
On large systems the first progress update can take longer than a later
solve. Reuse the plan only for the same specialized system. A trace is
specific to a starting root as well.

```julia
plan = prepare_certifier(H; precision=256)
@time tr = collect_hc_trace(plan, pt);
@time tr = collect_hc_trace(plan, pt);  # same input, warmed-up session
@time cert = certify_posteriori(plan, pt; trace=tr);
```

These last two timings separate numerical trace generation (including a
start refinement attempt) from certification. Certification itself can
still incur first-call compilation. For a full path measurement omit
`trace`. For repeated direct tracking, reuse `prepare_tracker(H)`.

## Threads and output

Start Julia with `julia --project=. --threads=4` or set the Julia extension's
thread count before restarting the REPL. Check `Threads.nthreads()`.
Threads alone do not enable parallel certification: pass `threading=true`.
Use [parallel blocks](posteriori/certification.md#Parallel-certification)
on one long trace or [parallel paths](monodromy/solving.md) for a graph.
A short path may stay serial.

In an interactive terminal, long calls show progress by default.
`show_display=false` hides progress. A trailing semicolon instead suppresses
the result printed by the REPL. See the [Examples Gallery](examples.md)
for scripts to try next.
