# Use the archived benchmark helpers; never overwrite the package checkout.
const suite=get(ENV,"CHT_BENCH_DIR",@__DIR__)
const srcdir=joinpath(dirname(Base.active_project()),"src")
const tags=copy(ARGS);empty!(ARGS)
include(joinpath(suite,"run.jl"))
const mode=Ref(:base)
const times=Dict{Symbol,UInt64}()
const counts=Dict{Symbol,Int}()
const auditrows=Ref(0)
function tick(k,t)
    times[k]=get(times,k,UInt64(0))+time_ns()-t
    counts[k]=get(counts,k,0)+1
end
function subst(s,a,b)
    occursin(a,s) || error("missing benchmark source anchor: "*a)
    replace(s,a=>b)
end
function slice(s,a,b)
    s[first(findfirst(a,s)):prevind(s,first(findfirst(b,s)))]
end
function proof(S,a,b,x,t,A,R,B,I0,r)
    all(v->isfinite(v)&&0<v<=0.1,r) || return nothing
    rb=B .* cc.(r)
    D=CHT._secant_shared_defect(S,x,t,rb,A,I0)
    # Complex boxes: induced row norm of the realification, with weights r.
    for i in eachindex(r)
        y=max(abs(real(R[i])),abs(imag(R[i])))
        z=sum((abs(real(D[i,j]))+abs(imag(D[i,j])))*cc_real(r[j]) for j in eachindex(r))
        (y+z)<cc_real(7//8)*cc_real(r[i]) || return nothing
    end
    all(p->all(contains.(p.x+rb,CHT._endpoint_enclosure_x(S,p))),(a,b)) || return nothing
    true
end
const cc_real=ArbField(256)
function arbprobe(c)
    r=max.(c.base,4 .* CHT._box_norm.(c.R)./Float64(c.rho))
    proof(c.sys,c.p0,c.p1,c.x,c.t,c.A,c.R,c.B,c.I_n,r)
end
function fp(S,a,b;other=nothing)
    @assert !S.projective_coordinates
    CHT._has_tangent(a)&&CHT._has_tangent(b) || return nothing
    ta=cc(a.t); dt=cc(b.t)-ta
    t=CHT.TaylorModel3(ta,dt,cc(0),cc(0),cc(0),cc_real(1))
    x=[CHT._endpoint_cubic(a.x[i],b.x[i],dt*a.v[i],dt*b.v[i],cc_real(1)) for i in eachindex(a.x)]
    pars=ComplexF64.((S.p_start...,S.p_end...,S.p_const...))
    coeffs=[map(z->ComplexF64(getproperty(v,z)),(:c0,:c1,:c2,:c3)) for v in x]
    pt(u)=[evalpoly(u,cs) for cs in coeffs]
    tv(u)=ComplexF64(ta)+u*ComplexF64(dt)
    raw=S.compiled
    J=ComplexF64.(raw.func_Jx(pt(0.5),tv(0.5),pars...))
    all(isfinite,J) || return nothing
    fac=lu(J;check=false); issuccess(fac) || return nothing
    M=inv(fac);all(isfinite,M) || return nothing
    r=fill(max(1e-12,a.radius,b.radius),length(x))
    for u in (0.25,0.5,0.75)
        f=M*ComplexF64.(raw.func_H(pt(u),tv(u),pars...))
        r=max.(r,4 .* max.(abs.(real.(f)),abs.(imag.(f))) ./ 0.875)
    end
    all(v->isfinite(v)&&0<v<=0.1,r) || return nothing
    A=cc.(M)
    F=CHT._secant_jacobian_model.(evaluate_H(S,x,t),Ref(t))
    R=[CHT.evaluate_taylor(reduce(+,(F[j]*A[i,j] for j in eachindex(x)))) for i in eachindex(x)]
    B=CHT._acb_unit_box_vector(cc,cc_real,length(x));I0=CHT._acb_identity_matrix(cc,length(x))
    if !isnothing(other)
        c,r_arb=other
        aonly=proof(S,a,b,x,t,A,R,B,I0,r_arb)
        ronly=proof(S,a,b,c.x,c.t,c.A,c.R,B,I0,r)
        println("SWAP ",auditrows[]," ",!isnothing(aonly)," ",!isnothing(ronly)," ",maximum(r_arb./r))
    end
    proof(S,a,b,x,t,A,R,B,I0,r)
end
function trackprobe(fun,args...)
    t=time_ns();v=fun(args...);tick(isnothing(v) ? :miss : :hit,t);v
end
function old(S,a,b,P)
    CHT._secant_certificate(S,a,b,7//8,1e-12,.1,nothing;cubic=true,radius_policy=c->begin
        if mode[]===:arb
            v=trackprobe(arbprobe,c)
            # Outer cert reconstructs the enclosure, so return the actual r and certified bound.
            if !isnothing(v)
                r=max.(c.base,4 .* CHT._box_norm.(c.R)./Float64(c.rho))
                if get(ENV,"CHT_SWAP_AUDIT","0")=="1" && auditrows[]<10
                    auditrows[]+=1;fp(S,a,b;other=(c,r))
                end
                return (r,Float64(7//8))
            end
        end
        search(R,Y,Z,L,base,hi,rho;kw...)=CHT._positive_radius_search(R,Y,Z,L,base,hi,rho;growth=1.005)
        w=CHT._irred40_witness(c,P.pol.hessian;radius_search=search)
        isnothing(w) ? nothing : (w.r,w.bound)
    end)
end
function attempt(S,a,b,P)
    if mode[]===:fp
        hit=trackprobe(fp,S,a,b)
        !isnothing(hit) && return hit
    end
    old(S,a,b,P)
end
s=read(joinpath(suite,"run.jl"),String)
s=slice(s,"function certify","function study")
block=slice(s,"hit=CHT._secant_certificate","            if isnothing(hit)")
s=subst(s,"function certify(","function benchcert(")
s=subst(s,block,"hit=attempt(S,a,b,P)\n")
Base.include_string(Main,s)

# Profile the exact baseline, instrument only the separate phase run.
sec=read(joinpath(srcdir,"posteriori_certification.jl"),String)
sec=slice(sec,"function _secant_certificate(","    for r in unique([base,max(base,2Y")
sec=subst(sec,"function _secant_certificate(","function _phasecert(")
for (anchor,insert) in [("CC, RR = sys.CC","tt=time_ns(); "),("Jmid = evaluate_Jac","Main.tick(:predictor,tt);tt=time_ns(); "),("F = _secant_jacobian_model","Main.tick(:inverse,tt);tt=time_ns(); "),("B = _acb_unit_box_vector","Main.tick(:residual,tt);tt=time_ns(); "),("hit = radius_policy","Main.tick(:range,tt); ")]
    global sec=subst(sec,anchor,insert*anchor)
end
Base.include_string(CHT,sec*"end\n")
function install_phase()
    l=readlines(joinpath(srcdir,"weighted_secant.jl"))
    ws=join(vcat(l[212:222],["L=Main.bounds_t(H,c.A,CC,RR)"],l[224:230]),"\n")
    ws=subst(ws,"_weighted_secant_witness(","_phasewitness(")
    for (anch,pre) in [("CC,RR=c.sys","tt=time_ns(); "),("pars=[","Main.tick(:Z,tt);tt=time_ns(); "),("hit=radius_search","Main.tick(:hessian_L,tt);tt=time_ns(); "),("isnothing(hit)","Main.tick(:radius,tt);tt=time_ns(); ")]
        ws=subst(ws,anch,pre*anch)
    end
    Base.include_string(CHT,ws)
end
install_phase()
function runphase(P,pts)
    t=time_ns();ns=nodes(P.S,pts);tick(:nodes,t)
    hit=CHT._phasecert(P.S,ns[1],ns[2],7//8,1e-12,.1,nothing;cubic=true,radius_policy=c->begin
        w=CHT._phasewitness(c,P.pol.hessian;growth=1.005)
        isnothing(w) ? nothing : (w.r,w.bound)
    end)
    @assert !isnothing(hit)
end
function studyfast(tag,P)
    hc=CHT.posteriori_hc_homotopy(CHT.prepare_posteriori_tracker(P.S))
    trace()=CHT.collect_hc_trace(hc,ComplexF64.(P.start))
    firsthc=trace();@assert firsthc.success
    hct=median([(@elapsed v=trace()) for _ in 1:9])
    pts=CHT._prepare_trace_points(P.S,firsthc.trace;time_map=CHT._posteriori_default_time_map(P.S.source))
    @assert first(pts).t==0 && last(pts).t==1
    if get(ENV,"CHT_SWAP_AUDIT","0")=="1"
        auditrows[]=0;mode[]=:arb
        rr,_=benchcert(P,pts,1);@assert all(z->all(last,z),rr);return
    end
    if startswith(tag,"wilkinson")
        runphase(P,pts); GC.gc()
        samples=Dict{Symbol,Vector{Float64}}()
        for _ in 1:101
            empty!(times);empty!(counts)
            t=@elapsed runphase(P,pts)
            for (k,n) in times;push!(get!(samples,k,Float64[]),n/1e6);end
            push!(get!(samples,:total,Float64[]),1e3*t)
        end
        println("PHASE_MEDIAN_MS ",tag," ",[(k,median(samples[k]),quantile(samples[k],0.9)) for k in sort(collect(keys(samples)))])
    end
    ep=nothing
    orders=startswith(tag,"wilkinson") ? (:base,:arb,:fp,repeat([:base,:arb,:fp,:fp,:arb,:base],8)...) : (:base,:arb,:fp, :base,:arb,:fp, :fp,:arb,:base)
    for (j,m) in enumerate(orders)
        mode[]=m;empty!(times);empty!(counts);GC.gc()
        s=@timed benchcert(P,pts,1)
        r,e=s.value; @assert all(z->all(last,z),r)
        isnothing(ep) || @assert all(isequal.(e,ep));ep=e
        println("ROW ",join((tag,j,m,length(pts),sum(length,r),hct,s.time,s.bytes,get(counts,:hit,0),get(counts,:miss,0),get(times,:hit,0)/1e9,get(times,:miss,0)/1e9)," "));flush(stdout)
    end
end
for tag in tags
    println("BEGIN ",tag);flush(stdout)
    P=setup(tag);Base.invokelatest(studyfast,tag,P)
end
