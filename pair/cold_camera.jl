# No package imports or warmup before including the actual user example.
start_ns = time_ns()
module FivePoint
begin_ns = time_ns()
width = include("../examples/vision/five_point.jl")
end_ns = time_ns()
end
end_ns = time_ns()
println("COLD_SCRIPT seconds=", (FivePoint.end_ns-FivePoint.begin_ns)*1e-9,
        " including_module=", (end_ns-start_ns)*1e-9)
println("width=",FivePoint.width," graph=", FivePoint.result.diagnostics)
flush(stdout)

# Do the slow comparison only after stopping the clock, on the same graph.
using Test
using CertifiedHomotopyTracking
oracle = abspath(joinpath(@__DIR__,"..","test","five_point.jl"))
Base.include_string(Main, last(split(read(oracle,String),"\nend\n";limit=2)),oracle)
