using CertifiedHomotopyTracking, SHA
const CH=CertifiedHomotopyTracking
const CHT=CH
include("../benchmark/row/tail4_row_path.jl")
include("../bench_family/register_kernel.jl")
include("kernels.jl")
include("hybrid.jl")
BLAS.set_num_threads(1)
const tag=only(ARGS)
const ed=startswith(tag,"seed")
const dir=joinpath(@__DIR__,"..","bench_kpost","fixtures",tag)
if !ed
    include(joinpath(dir,"system.jl"));include(joinpath(dir,"jac.jl"))
end
function setup()
    cc=AcbField(ed ? 256 : 53)
    if ed
        vv=map(readlines(`python3 $(joinpath(@__DIR__,"fixture.py")) $(joinpath(@__DIR__,"inputs",tag*".json"))`)) do l
            q=parse.(Rational{BigInt},split(l));[cc(q[i],q[i+1]) for i=1:2:length(q)]
        end
        p,q,x0=vv;m=parse(Int,split(tag,"-m")[2])
        @variables x y z l a b d
        g=x^2+y^2
        F=[2*(x-a)-2m*l*g^(m-1)*x,2*(y-b)-2m*l*g^(m-1)*y,2*(z-d)+4l*z^3,z^4-g^m]
        S=make_edge_system(compile_edge_homotopy(F,[x,y,z,l],[a,b,d]),p,q)
        comp=jac_only(compile_seed4_shear(m),true,nothing)
        proto=make_edge_system(comp,[p;cc(0)],[q;cc(0)])
        roots=[(1,x0)]
    else
        S,x0=make_system(cc)
        cp=S.compiled
        # Keep old Jacobian in the historical TM3 branch, exact Rust order
        # for the Tail4 tube branch. Point and node code is unchanged.
        jf=(x,t,pars...)-> (t isa Reuse.Tail4 ? orderedjac(x,t,pars...) : cp.func_Jx(x,t,pars...))
        S.compiled=CH.CompiledHomotopy((s===:func_Jx ? jf : getproperty(cp,s) for s in fieldnames(typeof(cp)))...)
        comp=nothing;proto=S
        roots=isfile(joinpath(dir,"starts.tsv")) ? map(readlines(joinpath(dir,"starts.tsv"))) do l
            v=parse.(Int,split(l));(v[1],[cc(v[j],v[j+1]) for j=2:2:length(v)])
        end : [(1,x0)]
    end
    pol=CH._weighted_secant_policy(proto;cubic=true)
    hc=CH.posteriori_hc_homotopy(CH.prepare_posteriori_tracker(S))
    (;S,roots,pol,comp,hc)
end
function points(P,x)
    a=time_ns()
    x0=CH._refine_start_for_hc_trace(P.S,x,0;radius=1e-8,tau=.125)
    tr=CH.collect_hc_trace(P.hc,ComplexF64.(x0)); @assert tr.success
    pts=CH._prepare_trace_points(P.S,tr.trace;time_map=CH._posteriori_default_time_map(P.S.source))
    pts=[(;t=Rational{BigInt}(p.t),p.x) for p in pts]
    hc=(time_ns()-a)*1e-9
    if tag=="seed4-m5"
        fixed=map(readlines(joinpath(@__DIR__,"inputs","seed4-m5-trace.csv"))) do l
            v=split(l,',');(;t=parse(Rational{BigInt},v[1]),x=[P.S.CC(parse(Float64,v[j]),parse(Float64,v[j+1])) for j=2:2:length(v)])
        end
        # Use the original data irrespective of cross-machine HC roundoff.
        @assert length(fixed)==40 && fixed[1].t==pts[1].t && fixed[end].t==pts[end].t
        return fixed,hc
    end
    pts,hc
end
record5(xs...)=open(io->println(io,join(xs,'\t')),"weighted.tsv","a")
function bench(P)
    for rep=0:2,(id,x) in (rep==0 ? P.roots[1:1] : P.roots)
        pts,hc=points(P,x);ep=nothing
        for hybrid in (isodd(rep) ? (true,false) : (false,true))
            GC.gc(); ti=time_ns()
            try
                out=replay(P.S,x,pts,P.pol;hybrid,merge=!hybrid,shear=P.comp)
                sec=(time_ns()-ti)*1e-9;s=out.st
                if out.ok
                    @assert s.links==s.boxes && s.boxes==s.fast+s.wtime+s.switch
                    bb=CH._endpoint_enclosure_x(P.S,out.endpoint)
                    isnothing(ep) || @assert all(isequal.(ep,bb))
                    ep=bb
                end
                record5(tag,id,rep,hybrid,out.ok,sec,hc,length(pts),precision(P.S.CC),
                    (getfield(s,i) for i in 1:fieldcount(WStats))...)
            catch err
                record5(tag,id,rep,hybrid,"error",(time_ns()-ti)*1e-9,hc,length(pts),precision(P.S.CC),replace(sprint(showerror,err),'\n'=>' '))
                showerror(stderr,err,catch_backtrace());println(stderr)
                rethrow()
            end
        end
        println(tag," ",id," round ",rep);flush(stdout)
    end
end
install_pair()
Base.invokelatest(bench,setup())
