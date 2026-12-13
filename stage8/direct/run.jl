using CertifiedHomotopyTracking, Nemo, LinearAlgebra
import CertifiedHomotopyTracking as CH
include("../../benchmark/row/tail4_row_path.jl")
include("register_kernel.jl")
include("projective.jl")
BLAS.set_num_threads(1)
const C=AcbField(256)
const tag,mode=ARGS[1:2]
const src=joinpath(@__DIR__,"..","snapshot","inputs",tag)
include(joinpath(src,"system.jl"))
include(joinpath("..","..","programs",tag,"charts.jl"))
const starts=[include_string(Main,line) for line in readlines(joinpath(src,"roots.txt"))]

function withkernels(s,h,j,dt)
    q=deepcopy(s);cp=s.compiled
    q.compiled=CH.CompiledHomotopy(h,j,dt,(getfield(cp,i) for i=4:fieldcount(typeof(cp)))...)
    q
end
function setup(s0)
    s=CH.system_with_precision(s0,53)
    atlas=[withkernels(s,compiled_f[i],compiled_j[i],i==1 ? s.compiled.func_dt : compiled_dt[i])
           for i in eachindex(compiled_j)]
    for t in s.CC.([0,.375,1])
        pt=s.CC.(starts[1])
        @assert all(Nemo.overlaps.(s.CC.(CH.evaluate_Jac(s,pt,t)),compiled_j[1](pt,t)))
        @assert all(Nemo.overlaps.(s.CC.(CH.evaluate_H(s,pt,t)),compiled_f[1](pt,t)))
    end
    atlas
end
function measure(atlas,hom,ids,path)
    cc=atlas[1].CC
    # One untimed root, including normal retries and any chart changes.
    w=@timed direct_path(atlas,cc.(starts[first(ids)]),hom)
    println((;tag,mode,warmup=w.time,status=w.value.status,steps=w.value.steps));flush(stdout)
    open(path,"w") do io
        println(io,"system\tmode\troot\tok\tstatus\tsteps\tbuilds\tbits\tswitches\tt\tseconds\tbytes\tgc_s\tcompile_s")
        for i in ids
            GC.gc(false)
            x=cc.(starts[i])
            r=@timed direct_path(atlas,x,hom)
            v=r.value
            println(io,join((tag,mode,i,v.ok,v.status,v.steps,v.builds,v.bits,v.switches,v.t,
                             r.time,r.bytes,r.gctime,r.compile_time),'\t'))
            flush(io)
        end
    end
end
@assert mode in ("affine","hom")
ids=length(ARGS)==5 ? (parse(Int,ARGS[4]):parse(Int,ARGS[5])) : eachindex(starts)
measure(setup(sys),mode=="hom",ids,ARGS[3])
