# GAP Computations

After solving enough correspondences, convert the monodromy data to a GAP
permutation group and ask GAP for group-theoretic information.

## From four roots to permutations

Continue from the four-root `result` in [Solving Monodromy](solving.md).
The six edges of the complete graph on four vertices give three
independent cycles when all edges are complete.

```julia
perms = get_permutations(4, result)
G = build_gap_group(4, result)
if G !== nothing
    @show GAP.Globals.StructureDescription(G)
    @show galois_width(G)
end
```

## A loop that swaps two roots

For `x^2 = p` a triangle enclosing the origin exchanges the two roots.
Only one solution over the first vertex is supplied. With three edges,
there is one independent cycle.

```@repl gap_loop
using CertifiedHomotopyTracking
@variables x p;
compiled = compile_edge_homotopy([x^2 - p], [x], [p]);
vertices = [vertex([1], [1]), vertex([im]), vertex([-1-im])];
result = solve_monodromy(compiled, vertices; max_roots=2)
result.success
perms = get_permutations(2, result)
G = build_gap_group(2, result);
G === nothing
GAP.Globals.Size(G)
GAP.Globals.StructureDescription(G)
galois_width(G)
```

```@setup gap_loop
@assert result.success && perms == [[2,1]]
@assert G !== nothing && GAP.Globals.Size(G) == 2
```

## What is certified?

`get_permutations(n, result)` uses only **complete** edge bijections.
It labels the fibers along a spanning tree and computes a permutation
for each remaining edge. No cycle means no generator, and
`build_gap_group` returns `nothing`. Check for this before calling GAP.
Disconnected complete edges do not define permutations on one common
fiber; restrict the input to one connected component first.

The example proves the full group because the transposition generates
all of `S₂`. In general these permutations generate a certified subgroup.
Even a completed graph need not contain every possible monodromy action.

```@docs
get_permutations
build_gap_group
galois_width
```
