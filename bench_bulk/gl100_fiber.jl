# Reuse the exact programs exported for root 13. Timed paths are disjoint
# between the two cohorts. Audit raw final fibers in a separate process.
include("run.jl")
@assert tag=="gl6" && DEG==100 && n36==1 && length(starts)==100
BLAS.set_num_threads(1)
const failed_ids=vcat(8:19,32:44,58:69,83:94)
const cohorts=(failed_ids,setdiff(1:100,failed_ids))
@assert length(failed_ids)==49 && sort(vcat(cohorts...))==collect(1:100)

function dump_real(x)
    ptr=ccall((:arb_dump_str,Nemo.libflint),Ptr{UInt8},(Ref{ArbFieldElem},),x)
    try
        unsafe_string(ptr)
    finally
        ccall((:flint_free,Nemo.libflint),Cvoid,(Ptr{UInt8},),ptr)
    end
end

function warm(atlas,hom)
    s=atlas[1];cc=s.CC
    # A short prefix only. Also compile the alternate chart before timing.
    w=direct_path(atlas,cc.(starts[13]),hom;stop=1/128)
    @assert w.ok
    if hom
        unit=cc(s.RR("0 +/- 1"),s.RR("0 +/- 1"))
        x=[cc(1)]
        @assert !isnothing(chart_transition(s,x,s.RR(0),2.0^-20,(x,0.0,x),unit,1,2,atlas[2]))
        @assert direct_path(reverse(atlas),x,false;stop=1/512).ok
    end
end

function measure(mode)
    @assert mode in ("jl-on","jl-off")
    hom=mode=="jl-on"
    atlas=setup(mode;slp_H=true)
    @assert atlas[1].compiled.func_H===compiled_f[1]
    println("prefix warmup s=",@elapsed warm(atlas,hom))
    GC.gc()
    open(joinpath(dir,mode*".tsv"),"w") do io
        println(io,"id\tcohort\tok\tstatus\tsteps\tbuilds\tbits\tswitches\tseconds\tbytes\tgc_s\tt\tchart\trad\tre\tim")
        for (cohort,ids) in pairs(cohorts)
            passed=0
            for i in ids
                GC.gc(false)
                x=atlas[1].CC.(starts[i])
                tm=@timed direct_path(atlas,x,hom)
                w=tm.value
                face,rad,_=w.endpoint
                z=only(face)
                passed+=w.ok
                println(io,join((i,cohort,w.ok,w.status,w.steps,w.builds,w.bits,w.switches,
                    tm.time,tm.bytes,tm.gctime,w.t,w.chart,rad,dump_real(real(z)),dump_real(imag(z))),'\t'))
                flush(io)
                if !w.ok || w.switches>0 || i==66
                    println((;mode,i,w.status,w.t,w.steps,w.switches,w.bits,tm.time));flush(stdout)
                end
            end
            println("COHORT ",mode," ",cohort," ",passed,"/",length(ids));flush(stdout)
            passed==length(ids) || break
        end
    end
end

function load_faces(mode)
    result=Dict{Int,NamedTuple}()
    for line in readlines(joinpath(dir,mode*".tsv"))[2:end]
        a=split(line,'\t')
        i=parse(Int,a[1])
        @assert !haskey(result,i)
        a[3]=="true" || continue
        @assert parse(Float64,a[12])==1
        z=C(Reuse.loadball(R,String(a[15])),Reuse.loadball(R,String(a[16])))
        result[i]=(;face=[z],chart=parse(Int,a[13]),rad=parse(Float64,a[14]))
    end
    result
end

# Check both last fibers against one 256-bit isolator in the original
# polynomial. Rechart the small isolator, not the broad final fibers.
function audit()
    off=load_faces("jl-off"); on=load_faces("jl-on")
    t=C(1); small=2.0^-100;unit=C(R("0 +/- 1"),R("0 +/- 1"))
    boxes=Dict{Int,AcbFieldElem}()
    open(joinpath(dir,"links.tsv"),"w") do io
        println(io,"id\tunique\tk\toff_link\ton_link\tcenter_re\tcenter_im")
        for i in sort(collect(intersect(keys(off),keys(on))))
            @assert off[i].chart==1
            x=CH.get_mid.(off[i].face)
            for _=1:8
                A=CH.get_mid.(CH.compute_preconditioner(sys,x,t))
                x=CH.get_mid.(x-A*CH.evaluate_H(sys,x,t))
            end
            A=CH.get_mid.(CH.compute_preconditioner(sys,x,t))
            ok,k=CH.krawczyk_test(sys,x,t,small,A,CH.evaluate_H(sys,x,t);rho=0.25)
            box=x .+ unit*C(small)
            linked=map((off[i],on[i])) do v
                image=rechart(box,1,v.chart,C)
                !isnothing(image) && CH.norm_inf(image-v.face)<v.rad
            end
            println(io,join((i,ok,k,linked...,dump_real(real(x[1])),dump_real(imag(x[1]))),'\t'))
            ok && all(linked) && (boxes[i]=box[1])
        end
    end
    separate=all(!Nemo.overlaps(boxes[i],boxes[j]) for i in keys(boxes) for j in keys(boxes) if j<i)
    println("ENDPOINTS linked=",length(boxes)," pairwise_separate=",separate)
    @assert length(boxes)==100 && separate
end

ARGS[2]=="audit" ? audit() : measure(ARGS[2])
