import CertifiedHomotopyTracking as CH
using Symbolics, Nemo, LinearAlgebra
BLAS.set_num_threads(1)
const C = AcbField(256)
const ids = (14,171,203,245,501,960)
const units = (C(1),C(0,1),C(-1),C(0,-1))
filename(i) = joinpath(@__DIR__,"dense5d4-$i-lazy.wit")
startpoint(i) = [units[1+(((i-1) >> (2j)) & 3)] for j in 4:-1:0]
function setup(run, args...)
    @assert Threads.nthreads() == BLAS.get_num_threads() == 1
    sys = Base.include(Main, joinpath(@__DIR__,"system.jl"))
    input = Base.invokelatest(CH.PolynomialInput,sys)
    Base.invokelatest(run,input,args...)
end
