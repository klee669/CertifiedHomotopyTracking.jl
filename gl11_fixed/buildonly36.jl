# The parent reads /proc while Julia waits here; no profiler in the measured process.
Base.cumulative_compile_timing(true)
function mark(name)
    c=Base.cumulative_compile_time_ns()
    println("COMPILE ",name," ",c[1]," ",c[2])
    println("RSS_STAGE ",name);flush(stdout);readline(stdin)=="go" || error("monitor")
end
mark("julia")
using CertifiedHomotopyTracking
import Nemo
const CH=CertifiedHomotopyTracking
mark("package")
include("live36support.jl")
const dir=joinpath(@__DIR__,"..","coarse_inputs","gl36")
mark("functions_fields")
include(joinpath(dir,"system.jl"))
const root36=Core.eval(Main,Meta.parse(only(readlines(joinpath(dir,"roots.txt")))))
const n36=length(root36)
const terms36=map(readlines(joinpath(dir,"terms"))) do l
    s=split(l);rat(z)=parse(Rational{BigInt},replace(z,"/"=>"//"))
    (parse(Int,s[1]),parse(Int,s[2]),Tuple(parse.(Int,s[3:end-2])),C(rat(s[end-1]),rat(s[end])))
end
const DEG=maximum(sum(t[3]) for t in terms36)
mark("input_system")
@assert n36==4 && length(F)==4 && sys.compiled===compiled36
