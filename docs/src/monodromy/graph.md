# Homotopy Graph

Monodromy tracking uses a graph of parameter points. A [`Vertex`](@ref) stores a
parameter value and the solutions currently known over that value. An [`Edge`](@ref)
stores the correspondences found by tracking paths between two vertices.

The high-level solver can build a complete graph automatically, so most examples
do not need to construct edges by hand. Build explicit edges only when you want
to track a chosen graph.

## Vertices And Edges

```@repl monodromy_graph
using CertifiedHomotopyTracking
v1 = vertex([1, -1], [1, 1])
v2 = vertex([cis(0.2), cis(0.3)])
e = edge(v1, v2)
e.correspondence12
```

## Custom Graph

Pass an explicit edge list to [`solve_monodromy`](@ref) when the complete graph
is not the graph you want to track. The following example builds a cyclic graph
on six vertices.

Use fresh edges for every solve. The solver fills each correspondence table
in place. Index pairs from another run do not prove transport for this
system or this ordering of the roots. Each endpoint must be one of the
supplied vertex objects, and each direction needs its own empty table.
Reuse the list of index pairs below, not the populated edges.

```@repl monodromy_graph_custom
using CertifiedHomotopyTracking
@variables x y p q;
F = [p*x^2 + 3y - 4, y^2 + q];
compiled = compile_edge_homotopy(F, [x, y], [p, q]);

v1 = vertex([1, -1], [1, 1]);
vertices = [v1; [vertex([cis(0.2k), cis(0.3k)]) for k in 1:5]];
connections = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 1)];
edges = build_edges(vertices, connections);
length(edges)
```

This example starts from just one root. A cycle can return to an already
known root and leave the graph incomplete. Inspect its status before
using the correspondences.

```@repl monodromy_graph_custom
result = solve_monodromy(compiled, vertices, edges; max_roots=4)
result.status
result.diagnostics
length(result.edges)
length.(getproperty.(result.edges, :correspondence12))
```

```@setup monodromy_graph_custom
@assert length(result.edges) == 6 && result.status == :stagnant
@assert result.diagnostics.total_failed_paths == 0
@assert all(e -> length(e.correspondence12) == 1, result.edges)
@assert all(e -> sort(reverse.(e.correspondence12)) == sort(e.correspondence21), result.edges)
```

```@docs
Vertex
Edge
vertex
edge
build_edges
```
