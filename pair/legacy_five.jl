# Run in the archived package environment using its original nested rings.
using Random, LinearAlgebra
BLAS.set_num_threads(1)
src = abspath("examples/5pt_problem/5pt_example.jl")
prefix = first(split(read(src,String),"x0 = p_list"))
prefix = replace(prefix, "include(\"" => "include(\"$(dirname(src))/")
Base.include_string(Main,replace(prefix,"vars = (X,Y,Z)"=>"field = AcbField(256)\n    vars = (X,Y,Z)"),src)
# The archived point evaluators omitted the ring's unused eta coordinate.
# This overload lives only in the driver. Taylor interval inputs (4 entries)
# and scalar evaluations pass through unchanged.
const LegacyMatrices = Union{Matrix,AbstractAlgebra.Generic.MatSpaceElem}
const LegacyArg = Union{Number,AcbFieldElem,Vector{AcbFieldElem},AbstractAlgebra.Generic.MPoly}
function CHT.evaluate_matrix(m::LegacyMatrices, x::Vector{AcbFieldElem})
    vals = length(x) == 3 && parent(m[1]) === _R ? [x; CCi(0)] : x
    return invoke(CHT.evaluate_matrix, Tuple{LegacyMatrices,LegacyArg}, m, vals)
end
rng = MersenneTwister(1)
points = [[cis(2pi*rand(rng)) for _ in bp] for _ in 1:3]
starts = include(joinpath(@__DIR__,"..","walkthrough","vision","data","five_point_starts.jl"))
acbs(xs) = [CCi(real(z),imag(z)) for z in xs]
seeds = acbs.(starts)
@assert length(seeds)==20 && all(i -> all(isequal.(seeds[i],p_list[i])), eachindex(seeds))
vs = [vertex(bp, seeds); vertex.(acbs.(points))]
println("legacy ",typeof(F)," bits=",precision(CCi)," seeds=",length(seeds)," vertices=",length(vs))
GC.gc()
println("BEGIN_SOLVE")
flush(stdout)
# Have the parent start its 96s clock before releasing this solver.
readline()
trial = @timed solve_monodromy(F, vs; max_roots=20, show_progress=false)
println("END_SOLVE seconds=",trial.time," jit=",trial.compile_time," status=",trial.value.status,
    " counts=",length.(getproperty.(trial.value.edges,:correspondence12)))
flush(stdout)
