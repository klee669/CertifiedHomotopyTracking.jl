import CertifiedHomotopyTracking as CH
using Symbolics, Nemo, LinearAlgebra, SHA

BLAS.set_num_threads(1)
@assert Threads.nthreads() == BLAS.get_num_threads() == 1
const C = AcbField(256)
const out = abspath("out")
const caps = (0, 32, 64, 128, 256, 512) # reciprocal, zero = adaptive
const policies = (:lazy, :eager)
const rounds = 4
mkpath(out)
note(x) = (println(x); flush(stdout))
note((; julia=VERSION, hc=pkgversion(CH.HomotopyContinuation), nemo=pkgversion(Nemo),
      blas=BLAS.get_num_threads(), cpu=Sys.CPU_NAME, package=pathof(CH)))

function input(tag)
    dir = joinpath(@__DIR__, "inputs", tag)
    sys = Base.include(Main, joinpath(dir, "system.jl"))
    start = Base.include_string(Main, only(readlines(joinpath(dir, "roots.txt"))))
    plan = CH.prepare_certifier(sys)
    @assert plan isa CH.TubePlan && precision(plan.input.system.CC)==256
    plan, start
end

function sample(plan, start, cap)
    @timed CH._tube_hc_trace(plan, start; max_step_size=cap)
end
function certify(plan, start, tr, p)
    @timed CH.certify_posteriori(plan, start; trace=tr, certification_chart=:affine,
        node_policy=p, max_depth=8, threading=false, coarsen=true, show_display=false)
end
function tracebytes(tr)
    io = IOBuffer()
    for a in tr.trace
        println(io, join([a.t; real.(a.x); imag.(a.x)], '\t'))
    end
    take!(io)
end
function stats(r, N)
    c = r.counts
    B, T, D = c.accepted, c.trials, c.splits
    M, W = B-D, T-B-D
    C_HC = r.certified_hc_nodes
    nodes = C_HC+D
    @assert r.original_segments == N && T == B+c.rejected && r.discarded_trials==0
    if r.success
        @assert length(r.links)==B-1 && all(r.links)
        @assert first(r.tubes).a.t==0 && last(r.tubes).b.t==1
        @assert 1<=M<=N && 0<=W<=3*(M-1) && T<=4*B-2*D-3
        if r.node_policy==:lazy
            @assert B+1<=nodes<=4*B-3*D-2 && c.interior==0
        else
            @assert nodes==N+1+D && c.interior==N-M
        end
    end
    (;N,B,T,C=nodes,C_HC,D,M,W,depth=r.max_depth,links=length(r.links),interior=c.interior)
end
mesh(r) = join((string(e.a.t,":",e.b.t,":",e.g,":",Int(e.ok)) for e in r.attempts),";")

function run_density(tag, plan, start)
    warm = sample(plan,start,Inf)
    @assert warm.value.success
    for p in policies
        w = certify(plan,start,warm.value,p)
        note((;tag,p,warmup_s=w.time, status=w.value.status))
    end
    # Each cap has exactly one measured trace, shared across policies and rounds.
    traces = map(caps) do k
        cap = k==0 ? Inf : 1.0/k
        GC.gc()
        h = sample(plan,start,cap)
        tr = h.value
        n = length(tr.trace)-1
        note((;tag,k,n,hc=tr.status,hc_s=h.time))
        @assert tr.success && n==tr.accepted_steps
        raw = tracebytes(tr)
        file = joinpath(out, "$tag-$k")
        write(file*".trace",raw)
        maxstep = maximum(abs,diff(getproperty.(tr.trace,:t)))
        @assert maxstep<=cap+1e-12
        (;k,cap,maxstep,tr,file,n,hc_s=h.time,hc_jit=h.compile_time,digest=bytes2hex(sha256(raw)))
    end
    refs = Dict{Int,Any}()
    meshes = Dict{Tuple{Int,Symbol},String}()
    for rep in 1:rounds
        # Reverse density order as well as the within-pair order.
        for idx in (isodd(rep) ? collect(eachindex(traces)) : reverse(collect(eachindex(traces))))
            f = traces[idx]
            k = f.k
            order = iseven(idx+rep) ? policies : reverse(policies)
            for (pos,p) in enumerate(order)
                GC.gc()
                z = certify(plan,start,f.tr,p)
                r = z.value
                counts = stats(r,f.n)
                m = mesh(r)
                @assert m == get!(meshes,(k,p),m)
                same = r.success && all(isequal.(get!(refs,k,r.endpoint_region),r.endpoint_region))
                if rep==1
                    write(f.file*"-$p.mesh",m)
                    if r.success
                        CH.save_certificate(r,f.file*"-$p.wit")
                    end
                end
                row = (;tag,k,cap=f.cap,maxstep=f.maxstep,rep,pos,policy=p,status=r.status,
                        counts...,hc_accepted=f.tr.accepted_steps,hc_rejected=f.tr.rejected_steps,
                        hc_s=f.hc_s,hc_jit_s=f.hc_jit,cert_s=z.time,gc_s=z.gctime,jit_s=z.compile_time,
                        bytes=z.bytes,paired_endpoint_equal=same,mesh_hash=bytes2hex(sha256(m)),trace_hash=f.digest)
                open(f.file*".partial",rep==1 && pos==1 ? "w" : "a") do io
                    rep==1 && pos==1 && println(io,join(keys(row),'\t'))
                    println(io,join(values(row),'\t'))
                end
                note((;tag,k,rep,p,status=r.status,counts...,cert_s=z.time,jit_s=z.compile_time,same))
            end
            @assert bytes2hex(sha256(tracebytes(f.tr)))==f.digest
            rep==rounds && mv(f.file*".partial",f.file*".tsv")
        end
    end
end

# Preserve the two original pairs of systems, one fresh process per pair.
for tag in ARGS
    @assert tag in ("gl36","seed4-m5","dense5d4","kat7")
    note("Preparing "*tag)
    plan0,x0 = input(tag)
    Base.invokelatest(run_density,tag,plan0,x0)
    GC.gc()
end
