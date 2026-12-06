
using CertifiedHomotopyTracking
using Random
Random.seed!(20261010)

@variables x
@variables c0, c1, c2, c3, c4, c5, c6, c7
PREC_BITS = 256
CC = AcbField(PREC_BITS)

F = [c7*x^7+c6*x^6+c5*x^5+c4*x^4+c3*x^3+c2*x^2+c1*x+c0]
bp = [CC(1/2), CC(9/7), CC(9/7), CC(45/7), CC(45/56), CC(-2/3), CC(1/3), CC(3/4)]
x0 = [CC(.0720838,-.481488)]
v1 = vertex(bp,[x0])

vars = [x]
pars = [c0, c1, c2, c3, c4, c5, c6, c7]
v1 = vertex(bp,[x0])
deg = length(pars)-1

compiled_homotopy = compile_edge_homotopy(F, vars, pars)

path_name = joinpath(@__DIR__, get(ENV, "CHT_OUTPUT", "results"))
mkpath(path_name)
filename = joinpath(@__DIR__, "random_polynomials_7.txt")
GAP.evalstr(string("Read(\"", filename, "\");"))
@gap("GaloisWidth := function(G)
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
")
@gap("GaloisWidth(G);") # 7


for (graph_type, r) in [("complete", 3), ("flower", 3), ("book", 3), ("complete", 6), ("flower", 6), ("book", 6), ("complete", 10), ("flower", 10), ("book", 10), ("flower", 5), ("book", 7)]
    n_nodes = graph_type == "complete" ? (r == 3 ? 4 : r == 6 ? 5 : 6) : graph_type == "flower" ? 2r + 1 : r + 2
    result_name = "results_$(graph_type)_rank_$(r).txt"
    result_filename = joinpath(path_name, result_name)
    isfile(result_filename) && occursin("tracking error count:", read(result_filename, String)) && continue
    gw_counts = Dict{Int, Int}()
    open(result_filename, "w") do file
        false_count = 0
        fail_correspondence_count = 0
        tracking_error_count = 0
        i = 1
        while i <= parse(Int, get(ENV, "CHT_TRIALS", "100"))
            try
                v1 = vertex(bp, [x0])
                vertices = [v1]
                for _ in 1:(n_nodes - 1)
                    rand_u = [CC(cis(rand()*2*pi)) for _ in 1:length(pars)]
                    push!(vertices, vertex(rand_u))
                end
                edge_pairs = Tuple{Int,Int}[]
                if graph_type == "complete"
                    for j in 1:n_nodes, k in (j+1):n_nodes
                        push!(edge_pairs, (j,k))
                    end
                elseif graph_type == "flower"
                    for j in 1:r
                        append!(edge_pairs, [(1,2j), (2j,2j+1), (2j+1,1)])
                    end
                else
                    push!(edge_pairs, (1,2))
                    for j in 3:n_nodes
                        append!(edge_pairs, [(1,j), (j,2)])
                    end
                end
                edges = build_edges(vertices, edge_pairs)
                elapsed = @elapsed monodromy_result = solve_monodromy(compiled_homotopy, vertices, edges; max_roots=deg)
                if isempty(monodromy_result)
                    throw(ErrorException("No monodromy result was generated."))
                end
                if length(monodromy_result[1].correspondence12) != deg
                    fail_correspondence_count += 1
                end
                dummy_filename = joinpath(path_name, "$(graph_type)_rank_$(r)_permutations.txt")
                perms = get_permutations(length(monodromy_result[1].correspondence12), monodromy_result)
                open(dummy_filename, "w") do perm_file
                    for (j, perm) in enumerate(perms)
                        write(perm_file, "p$(j-1):= PermList($perm);\n")
                    end
                    write(perm_file, "H:=Group(")
                    for j in 0:(length(perms)-1)
                        write(perm_file, j < length(perms)-1 ? "p$j," : "p$j")
                    end
                    write(perm_file, ");")
                end
                GAP.evalstr(string("Read(\"", dummy_filename, "\");"))
                A = @gap("StructureDescription(H);")
                gw = -1
                tf = string(@gap("IsomorphismGroups(G,H);"))
                if tf == "fail"
                    gw = @gap("GaloisWidth(H);")
                    gw_counts[gw] = get(gw_counts, gw, 0) + 1
                    false_count += 1
                    tf = "false"
                else
                    tf = "true"
                end
                write(file, "G#$i description: $A\n")
                write(file, "    isomorphic?: $tf\n")
                if tf == "false"
                    write(file, "    Galois width: $gw\n")
                end
                write(file, "    correspondences: $(length(monodromy_result[1].correspondence12))\n")
                write(file, "    tracking seconds: $elapsed\n")
                write(file, "    status: $(monodromy_result.status)\n\n")
                flush(file)
                println("TRIAL_DONE $graph_type $r $i $elapsed")
                i += 1
                GC.gc()
            catch e
                tracking_error_count += 1
                println("Error at i=$i: $(e)")
                tracking_error_count >= 20 && rethrow()
                continue
            end
        end
        write(file, "number of incomplete correspondences: $fail_correspondence_count\n")
        write(file, "false count: $false_count\n")
        write(file, "tracking error count: $tracking_error_count\n")
        write(file, "Galois width counts:\n")
        for (k,v) in sort(collect(gw_counts))
            write(file, "gw = $k occurred $v times\n")
        end
    end
end
