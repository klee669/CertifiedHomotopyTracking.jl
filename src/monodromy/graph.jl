# ------------------------------------------------------------------------------
# High-Level Interface
# ------------------------------------------------------------------------------
# Exporting Vertex/Edge allows users to inspect results and build custom graphs
export solve_monodromy, build_gap_group, vertex, edge, galois_width,
    Edge, Vertex, MonodromyResult, build_edges

# ------------------------------------------------------------------------------
# Data Structures
# ------------------------------------------------------------------------------
const PointType = Vector{AcbFieldElem}

"""
    Vertex

Node of a monodromy graph.

Fields:

- `base_point`: parameter value attached to the vertex.
- `solutions`: known solutions over `base_point`.
- `Edges`: incident graph edges.

Construct vertices with [`vertex`](@ref).
"""
mutable struct Vertex
    base_point::PointType
    solutions::Vector{PointType}
    Edges::Vector{Any} # Type Any to avoid circular dependency
end

function Base.getproperty(v::Vertex, name::Symbol)
    name === :sols && return getfield(v, :solutions)
    return getfield(v, name)
end

function Base.setproperty!(v::Vertex, name::Symbol, value)
    name === :sols && return setfield!(v, :solutions, value)
    return setfield!(v, name, value)
end

function Base.propertynames(v::Vertex, private::Bool=false)
    names = fieldnames(Vertex)
    return private ? (names..., :sols) : names
end

"""
    Edge

Undirected monodromy graph edge with tracked correspondences in both directions.

Fields:

- `node1`, `node2`: endpoint vertices.
- `correspondence12`: pairs `(i, j)` mapping solution `i` at `node1` to solution
  `j` at `node2`.
- `correspondence21`: reverse correspondences.

Construct edges with [`edge`](@ref) or [`build_edges`](@ref).
"""
mutable struct Edge
    node1::Vertex
    node2::Vertex
    correspondence12::Vector{Tuple{Int, Int}}
    correspondence21::Vector{Tuple{Int, Int}}
end

"""
    MonodromyResult

Return object from [`solve_monodromy`](@ref).

Fields:

- `vertices`, `edges`: mutated graph containing discovered solutions and correspondences.
- `success`: whether every edge reached `max_roots` correspondences.
- `status`: `:success` or `:stagnant`.
- `iterations`, `stagnant_iterations`: solve-loop counters.
- `max_roots`: target number of roots per edge.
- `diagnostics`: tracking method, transport counts and failures by oriented edge and root.

`MonodromyResult` behaves like its `edges` vector for indexing and iteration.
"""
struct MonodromyResult
    vertices::Vector{Vertex}
    edges::Vector{Edge}
    success::Bool
    status::Symbol
    iterations::Int
    stagnant_iterations::Int
    max_roots::Int
    diagnostics::NamedTuple
end

# Constructors
"""
    vertex(p)
    vertex(p, solutions)

Create a monodromy graph vertex at parameter point `p`.

Use `vertex(p, x0)` for one starting point, or `vertex(p, [x0, x1])` for several.
Ordinary Julia numbers are converted at the vertex precision (default 256 bits).
"""
function vertex(p::AbstractVector, solutions=PointType[]; precision=_point_precision(p))
    C = AcbField(precision)
    xs = !isempty(solutions) && !(first(solutions) isa AbstractVector) ? [solutions] : solutions
    return Vertex(_convert_fixed_const_values(C,p),
                  PointType[_convert_fixed_const_values(C,x) for x in xs], Any[])
end

"""
    edge(v, w)

Create an empty monodromy graph edge between vertices `v` and `w`.
"""
edge(p::Vertex, q::Vertex) = Edge(p, q, Tuple{Int,Int}[], Tuple{Int,Int}[])

Base.show(io::IO, v::Vertex) = print(io, "Vertex($(length(v.solutions)) solutions)")
Base.show(io::IO, e::Edge) = print(io, "Edge($(length(e.correspondence12)) correspondences)")
Base.show(io::IO, result::MonodromyResult) = print(
    io,
    "MonodromyResult(status=$(result.status), success=$(result.success), edges=$(length(result.edges)), iterations=$(result.iterations))",
)
Base.length(result::MonodromyResult) = length(result.edges)
Base.isempty(result::MonodromyResult) = isempty(result.edges)
Base.getindex(result::MonodromyResult, i::Int) = result.edges[i]
Base.iterate(result::MonodromyResult, state...) = iterate(result.edges, state...)

"""
    build_edges(vertices, edge_pairs) -> Vector{Edge}

Create graph edges from pairs of vertex indices and register each edge with its
endpoint vertices.

# Example

```julia
vertices = [vertex([i]) for i in 1:3];
edges = build_edges(vertices, [(1, 2), (2, 3), (3, 1)])
length(edges)
```
"""
function build_edges(vertices::Vector{Vertex}, edge_pairs::Vector{Tuple{Int, Int}})
    custom_edges = Edge[]
    for (i, j) in edge_pairs
        e = edge(vertices[i], vertices[j])
        push!(custom_edges, e)
        push!(vertices[i].Edges, e)
        push!(vertices[j].Edges, e)
    end
    return custom_edges
end
