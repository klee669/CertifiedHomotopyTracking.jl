import CertifiedHomotopyTracking as CH
using Symbolics, Nemo, LinearAlgebra, SHA

BLAS.set_num_threads(1)
@assert Threads.nthreads() == BLAS.get_num_threads() == 1
const C = AcbField(256)
const out = joinpath(@__DIR__, "raw")
const rounds = 4
note(args...) = (println(args...); flush(stdout))
logrow(io, fields...) = (println(io, join(fields, '\t')); flush(io))

function same_node(a, b)
    a.t == b.t && a.radius == b.radius && all(isequal.(a.x,b.x))
end

function compare_data(w, z)
    @assert isnothing(w.curves) && !isnothing(z.curves)
    @assert w.mode === z.mode && same_node(w.first,z.first)
    @assert length(w.tubes) == length(z.tubes) == length(z.curves)
    for (u,v,c) in zip(w.tubes,z.tubes,z.curves)
        @assert u.radii == v.radii && u.degree == v.degree && u.extra_columns == v.extra_columns
        @assert same_node(u.right,v.right) && length(u.inside) == length(v.inside)
        @assert all(same_node(a,b) for (a,b) in zip(u.inside,v.inside))
        for f in Iterators.flatten((c.p,c.A)), k in 0:Nemo.degree(f)
            x = Nemo.coeff(f,k)
            @assert Nemo.is_exact(real(x)) && Nemo.is_exact(imag(x))
        end
    end
end

function measure(input,start,path)
    load = @timed CH.load_certificate(input,path)
    check = @timed CH.verify_certificate(input,start,load.value)
    return (; result=check.value,load_s=load.time,verify_s=check.time,
             load_bytes=load.bytes,verify_bytes=check.bytes,
             gc_s=load.gctime+check.gctime,jit_s=load.compile_time+check.compile_time)
end

function paired(io,input,start,case,rep,order)
    measurements = map(order) do format
        file = getproperty(case,format)
        GC.gc()
        measure(input,start,file)
    end
    a,b = (m.result for m in measurements)
    same = a.success && b.success && all(isequal.(a.endpoint_region,b.endpoint_region))
    for (pos,(fmt,m)) in enumerate(zip(order,measurements))
        r = m.result
        logrow(io,case.id,rep,pos,fmt,r.status,r.tubes,r.nodes,r.links,r.failed_tube,
               r.max_q,same,m.load_s,m.verify_s,m.load_bytes,m.verify_bytes,m.gc_s,m.jit_s)
        if r.success
            @assert (r.tubes,r.nodes,r.links) == (case.B,case.nodes,case.B-1) && r.max_q < 1
        end
    end
    (a.success && b.success) && @assert same
    note((; id=case.id,rep,order,match=same,times=map(x->x.verify_s,measurements)))
end

function prepare(input,folder,id,meta)
    compact = joinpath(folder,id*".wit")
    explicit = joinpath(out,id*".v3.wit")
    w = CH.load_certificate(input,compact)
    conversion = @timed CH.save_certificate(w,explicit;format=:explicit,input)
    z = CH.load_certificate(input,explicit)
    compare_data(w,z)
    B = length(w.tubes)
    nodes = B+1+sum(length(e.inside) for e in w.tubes)
    logrow(meta,id,B,nodes,filesize(compact),filesize(explicit),conversion.time,
           conversion.compile_time,bytes2hex(sha256(read(compact))),bytes2hex(sha256(read(explicit))))
    return (;id,compact,explicit,B,nodes)
end

function run_system(tag,input,start)
    folder = joinpath(@__DIR__,tag in ("gl36","seed4-m5") ? "original" : "extension")
    @assert precision(input.system.CC)==256
    open(joinpath(out,tag*"-summary.tsv"),"w") do meta
        logrow(meta,:id,:B,:nodes,:compact_bytes,:explicit_bytes,:conversion_s,
            :conversion_jit_s,:compact_sha256,:explicit_sha256)
        cases = [prepare(input,folder,"$tag-$k-$p",meta)
                 for k in (0,32,64,128,256,512) for p in (:lazy,:eager)]
        open(joinpath(out,tag*"-runs.tsv"),"w") do io
            logrow(io,:id,:rep,:pos,:format,:status,:B,:nodes,:links,:failed,:max_q,:endpoint_equal,
                :load_s,:verify_s,:load_bytes,:verify_bytes,:gc_s,:jit_s)
            for rep in 0:rounds
                indices = rep == 0 ? (1:2) : isodd(rep) ? eachindex(cases) : reverse(eachindex(cases))
                for i in indices
                    order = iseven(rep+i) ? (:compact,:explicit) : (:explicit,:compact)
                    paired(io,input,start,cases[i],rep,order)
                end
            end
        end
    end
end

function main()
    note((; julia=VERSION,nemo=pkgversion(Nemo),cpu=Sys.CPU_NAME))
    for tag in ("gl36","kat7","dense5d4","seed4-m5")
        dir = joinpath(@__DIR__,"inputs",tag)
        note("Preparing ",tag)
        sys = Base.include(Main,joinpath(dir,"system.jl"))
        start = Base.include_string(Main,only(readlines(joinpath(dir,"roots.txt"))))
        input = Base.invokelatest(CH.PolynomialInput,sys)
        Base.invokelatest(run_system,tag,input,start)
    end
end
main()
