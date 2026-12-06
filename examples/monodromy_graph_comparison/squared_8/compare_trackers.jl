
using CertifiedHomotopyTracking
using Random
Random.seed!(20261010)

@variables x
@variables c1, c2, c3, c4, c5
PREC_BITS = 256
CC = AcbField(PREC_BITS)

F = [c5^2*x^8+c4^2*x^6+c3*x^4+c2*x^2+c1^2]
bp = [CC(1/2), CC(9/7), CC(9/7), CC(45/7), CC(45/56)]
x0 = [CC(.532331,-.457645)]
v1 = vertex(bp,[x0])

vars = [x]
pars = [c1, c2, c3, c4, c5]
v1 = vertex(bp,[x0])
deg = 8

compiled_homotopy = compile_edge_homotopy(F, vars, pars)


open(joinpath(@__DIR__, "tracker_comparison.txt"), "w") do file
    println(file, "trial tracker seconds gc_seconds bytes status first_edge min_edge max_edge group_order")
    for trial in 0:3
        Random.seed!(20261020 + trial)
        parameters = [copy(bp)]
        for _ in 1:6
            push!(parameters, [CC(cis(rand()*2*pi)) for _ in 1:length(pars)])
        end
        for posteriori in (iseven(trial) ? (false, true) : (true, false))
            vertices = [vertex(copy(parameters[1]), [copy(x0)])]
            for j in 2:7
                push!(vertices, vertex(copy(parameters[j])))
            end
            edge_pairs = Tuple{Int,Int}[]
            for j in 1:3
                append!(edge_pairs, [(1,2j), (2j,2j+1), (2j+1,1)])
            end
            edges = build_edges(vertices, edge_pairs)
            GC.gc()
            measured = @timed solve_monodromy(compiled_homotopy, vertices, edges; max_roots=deg, posteriori=posteriori)
            result = measured.value
            counts = [length(e.correspondence12) for e in result.edges]
            group = build_gap_group(counts[1], result)
            order = group === nothing ? "none" : string(GAP.Globals.Size(group))
            tracker = posteriori ? "posteriori" : "default"
            println(file, "$trial $tracker $(measured.time) $(measured.gctime) $(measured.bytes) $(result.status) $(counts[1]) $(minimum(counts)) $(maximum(counts)) $order")
            flush(file)
            println("BENCHMARK_DONE $trial $tracker $(measured.time)")
            flush(stdout)
        end
    end
end
