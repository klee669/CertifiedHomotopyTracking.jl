# Single-root ablation. No changes to the tracker, tolerances or time grid.
include("run.jl")
@assert ARGS==["gl6","jl-off","13"] && DEG==100 && length(starts)==100
const id13=13
const sequential=Ref(false)
# More specific only in this driver. Keep both branches in the same Julia world.
function Base.:^(a::Reuse.Tail4,n::Int)
    sequential[] || return Reuse.binary_power(a,n)
    n==0 ? one(a) : n>0 ? foldl(*,ntuple(_->a,n)) : error("negative exponent")
end

const old_sys=first(setup("jl-off"))
const old_h=old_sys.compiled.func_H
const slp_h=compiled_f[1]
tube_h(x,t,args...)=first(x) isa Reuse.Tail4 ? slp_h(x,t,args...) : old_h(x,t,args...)
const tube_sys=withkernels(old_sys,tube_h,compiled_j[1],old_sys.compiled.func_dt)
const slp_sys=withkernels(old_sys,slp_h,compiled_j[1],old_sys.compiled.func_dt)
const modes=(:serial,:binary,:rust_tube,:rust_all)
function select_system(mode)
    sequential[]=mode===:serial
    mode===:rust_all ? slp_sys : mode===:rust_tube ? tube_sys : old_sys
end

const ev13=evaluator(Reuse,Val(:plain),nothing,(s,y,t)->CH.evaluate_Jac(s,y,t),row_defect)
function solve13(mode,observer=nothing)
    s=select_system(mode)
    Reuse.arb_direct(s,s.CC.(starts[id13]);max_bits=512,evaluator=ev13,
                     certified_start=true,observe=observer)
end

# Use the same Hermite data, matrix, radius, full Taylor domain and restricted
# domain for every H implementation. Rebuild Y and Z only outside timed runs.
function probe13(mode,firstnode,full,step)
    s=select_system(mode)
    cc,rr=s.CC,s.RR
    x0,v,A,r,B=firstnode
    d=CH._tm_real_interval(cc,rr(full))
    tm(a,b)=Reuse.Tail4((a,b,cc(0),cc(0),cc(0)),d)
    x=tm.(x0,v); t=tm(cc(0),cc(1))
    f=CH.evaluate_H(s,x,t)
    j=CH.evaluate_Jac(s,x .+ B*cc(r),t)
    Y=[f[1]*(A[1,1]/cc(r))]
    Z=row_defect(j,A,B,cc,d)
    u=CH._tm_real_interval(cc,rr(step))
    bound(q,dom)=CH.norm_inf(Reuse.value.(q,Ref(dom)))
    K=Y+Z
    y,z,k=bound(Y,u),bound(Z,u),bound(K,u)
    y0,k0=bound(Y,cc(0)),bound(K,cc(0))
    println("PROBE ",(;mode,full,step,r,y,z,k,y0,k0))
    (;y,z,k,y0,k0)
end

# The final small isolator must be linked to every successful last fiber.
function audit13(runs)
    sequential[]=false
    t=C(1)
    x=CH.get_mid.(C.(first(runs).endpoint[1]))
    for _=1:8
        A=CH.get_mid.(CH.compute_preconditioner(sys,x,t))
        x=CH.get_mid.(x-A*CH.evaluate_H(sys,x,t))
    end
    r=2.0^-100
    A=CH.get_mid.(CH.compute_preconditioner(sys,x,t))
    ok,k=CH.krawczyk_test(sys,x,t,r,A,CH.evaluate_H(sys,x,t);rho=0.25)
    println("ENDPOINT ",(;ok,k,r,x))
    @assert ok
    for w in runs
        face,rad,_=w.endpoint
        shift=CH.norm_inf(x-C.(face))
        linked=R(shift)+R(r)<R(rad)
        println("LINK ",(;steps=w.accepted,shift,rad,linked))
        @assert linked
    end
end

function main13()
    BLAS.set_num_threads(1)
    runs=Dict{Symbol,Any}()
    initial=Dict{Symbol,Any}()
    println("START ",id13," ",starts[id13])
    for mode in modes
        observer=function(s,t,x,v,prev,hprev,A,r,B,proposed,full,ans)
            if !haskey(initial,mode)
                @assert iszero(t) && isnothing(prev)
                initial[mode]=(;data=(copy(x),copy(v),copy(A),r,B),full,step=ans.step,k=ans.k)
                println("FIRST ",(;mode,full,step=ans.step,k=ans.k,r,bits=precision(s.CC)))
            end
        end
        w=solve13(mode,observer)
        runs[mode]=w
        println("TRACK ",(;mode,w.status,w.accepted,w.builds,w.bits_used,w.t))
        flush(stdout)
    end
    @assert runs[:serial].status===:grid_exhausted && runs[:serial].accepted==0
    ref=initial[haskey(initial,:rust_tube) ? :rust_tube : :binary]
    for (full,step) in unique([(2.0^-46,2.0^-46),(ref.full,ref.step),
                               (initial[:binary].full,initial[:binary].step)])
        scores=[probe13(m,ref.data,full,step) for m in modes]
        @assert all(p->p.z==first(scores).z,scores)
        if full==ref.full && step==ref.step
            @assert scores[haskey(initial,:rust_tube) ? 3 : 2].k==ref.k
        end
    end
    valid=[runs[m] for m in modes if runs[m].status===:success && runs[m].t==1]
    isempty(valid) || audit13(valid)
    flush(stdout)
    # Warm the actual unobserved call apart from the recorded trials.
    for m in modes
        solve13(m)
    end
    open(joinpath(dir,"timings.tsv"),"w") do io
        println(io,"round\tmode\tstatus\tsteps\tbuilds\tbits\tseconds\tbytes\tgc_s")
        for (i,order) in enumerate((modes,reverse(modes),modes,reverse(modes)))
            for m in order
                GC.gc()
                tm=@timed solve13(m)
                w=tm.value; refw=runs[m]
                @assert w.status==refw.status && w.accepted==refw.accepted && w.builds==refw.builds
                @assert all(isequal.(w.rootbox,refw.rootbox))
                println(io,join((i,m,w.status,w.accepted,w.builds,w.bits_used,tm.time,tm.bytes,tm.gctime),'\t'))
                flush(io)
            end
        end
    end
    @assert length(valid)==3
end
main13()
