
"""
    build_gap_group(max_roots, edges_or_result)

Construct a GAP permutation group from monodromy edge correspondences.

Returns `nothing` if no valid permutations are available.
"""
function build_gap_group(max_roots::Int, edges::Vector{Edge})
    perms_vec = get_permutations(max_roots, edges)

    if isempty(perms_vec)
        @warn "No valid permutations found to build a group."
        return nothing
    end

    # Use GAP.Obj to convert Julia Vector to GAP List
    gap_perms = [GAP.Globals.PermList(GAP.Obj(p)) for p in perms_vec]

    # Create the group in GAP
    G = GAP.Globals.Group(gap_perms...)

    return G
end

build_gap_group(max_roots::Int, result::MonodromyResult) =
    build_gap_group(max_roots, result.edges)

"""
    galois_width(G::GAP.GapObj)

Calculate the Galois width of a GAP group using a GAP helper function.
"""
function galois_width(G::GAP.GapObj)
    # Define the function in GAP (unconditional definition)
    @gap("""
    GaloisWidth := function(G)
      local X, M, C, phi;
      if IsTrivial(G) then return 1;
      elif IsNaturalSymmetricGroup(G) or IsNaturalAlternatingGroup(G) then
        X := OrbitsDomain(G)[1];
        if Length(X) = 4 then return 3;
        else return Length(X);
        fi;
      elif IsCyclic(G) then return Maximum(Factors(Order(G)));
      elif not IsTransitive(G) then
        return Maximum(List(Orbits(G),
          O -> GaloisWidth(Image(ActionHomomorphism(G,O)))
        ));
      else
        X := OrbitsDomain(G)[1];
        if not IsPrimitive(G) then
          phi := ActionHomomorphism(G,Blocks(G, X),OnSets);
          return Maximum(GaloisWidth(Kernel(phi)), GaloisWidth(Image(phi)));
        elif IsSimple(G) then
          M := List(ConjugacyClassesMaximalSubgroups(G), H -> Representative(H));
          return Minimum(List(M, H -> Order(G)/Order(H)));
        else
          C := CompositionSeries(G);
          return Maximum(List([1..Length(C)-1],
            i -> GaloisWidth(C[i]/C[i+1])
          ));
        fi;
      fi;
    end;
    """)

    return GAP.Globals.GaloisWidth(G)
end

function _complete_edge(e, n)
    f, b = e.correspondence12, e.correspondence21
    return length(f) == length(b) == n &&
        sort(first.(f)) == 1:n && sort(last.(f)) == 1:n &&
        sort(reverse.(f)) == sort(b)
end

# Label every fiber by transport from one base vertex. An unused edge
# followed by inverse transport gives one fundamental-cycle permutation.
"""
    get_permutations(n, edges_or_result)

Use complete edge bijections to label the fibers along a spanning tree.
Return one permutation of `1:n` per non-tree edge. Incomplete edges are
ignored. The complete edges must form a connected graph; an empty graph
or a tree yields no generators.
"""
function get_permutations(n::Integer, edges::Vector{Edge})
    complete = filter(e -> _complete_edge(e,n), edges)
    isempty(complete) && return Vector{Int}[]
    base = first(complete).node1
    labels = IdDict{Vertex,Vector{Int}}(base => collect(1:n))
    queue = [base]
    tree = Base.IdSet{Edge}()
    for v in queue
        for e in complete
            v === e.node1 || v === e.node2 || continue
            forward = v === e.node1
            dest = forward ? e.node2 : e.node1
            haskey(labels,dest) && continue
            f = last.(sort(forward ? e.correspondence12 : e.correspondence21))
            labels[dest] = f[labels[v]]
            push!(tree,e)
            push!(queue,dest)
        end
    end
    permutations = Vector{Int}[]
    for e in complete
        e in tree && continue
        haskey(labels,e.node1) || throw(ArgumentError("disconnected complete edges"))
        f = last.(sort(e.correspondence12))
        push!(permutations, invperm(labels[e.node2])[f[labels[e.node1]]])
    end
    return permutations
end
get_permutations(n::Integer, result::MonodromyResult) = get_permutations(n,result.edges)
