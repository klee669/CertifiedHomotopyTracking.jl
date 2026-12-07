include("posteriori_first_piece.jl")

function prepare_cost(log,tag)
    function stage(f,k)
        m=@timed Base.invokelatest(f)
        log(tag,k,1,m.time,m.bytes,m.gctime)
        m.value
    end
    sys=stage(build_fixed_system,:original_system)
    comp0=stage(()->compile_seed4_shear(5),:shear_system)
    comp=stage(()->jac_only(comp0,true,nothing),:cse_jacobian)
    p=stage(:hessian_policy) do
        # Only the source equations are read by the symbolic Hessian builder.
        seed=make_edge_system(comp,AcbFieldElem[sys.p_start...,sys.CC(0)],AcbFieldElem[sys.p_end...,sys.CC(0)])
        CHT._weighted_secant_policy(seed)
    end
    h=(args...)->p.hessian(args...)
    full=(args...)->p.full_hessian(args...)
    (;sys,comp,policy=CHT._WeightedSecantPolicy(h,full))
end

function prepared_path(P,pts)
    (;sys,comp,policy)=P
    original=CHT._prepare_certified_trace_nodes(sys,pts;node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
    map(1:length(pts)-1) do i
        S,M=shear_edge(sys,original[i:i+1],comp;verbose=false)
        pair=[(t=pt.t,x=M(pt.x)) for pt in pts[i:i+1]]
        ns=CHT._prepare_certified_trace_nodes(S,pair;node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
        links=[node_link(sys,S,o,n,M) for (o,n) in zip(original[i:i+1],ns)]
        (;leaves=replay_edge(S,ns,policy,nothing),links)
    end
end

const phases=(:all_switched,:piece_coords,:piece_H,:piece_AF,:Z,:jac_dt,:mid_inverse,:full_H,:full_AF,:hessian,:hessian_L,:radius)
const pns=zeros(UInt64,length(phases));const pb=zeros(Int,length(phases));const pc=zeros(Int,length(phases))
@inline phase_stamp()=(time_ns(),Base.gc_bytes())
@inline function end_phase_cost(i,(t,b))
    pns[i]+=time_ns()-t;pb[i]+=Base.gc_bytes()-b;pc[i]+=1;nothing
end
function instrument_switched(src)
    s=rearrange_checks(src;first_only=true)
    function wrap(i,a,b=a)
        @assert length(findall(a,s))==1 && length(findall(b,s))==1
        firstpos=first(findfirst(a,s));lastpos=last(findfirst(b,s))
        @assert firstpos<=lastpos
        s=s[1:prevind(s,firstpos)]*"st=Main.phase_stamp(); "*s[firstpos:lastpos]*"; Main.end_phase_cost($i,st)"*s[nextind(s,lastpos):end]
    end
    wrap(2,"V=piece(j,residual_pieces)","V[2i] for i in 1:n]")
    wrap(3,"f=Main.pooled_H(sys,xx,last(V),pool)")
    wrap(4,"Main.pooled_AF!(out,w,C,f)","sub .= max.(sub,out)")
    wrap(5,"Z=Main.reused_Z(sys,t,jac,C,ids)")
    wrap(6,"jac=hcat(evaluate_Jac(sys,x,t),evaluate_dt(sys,x,t))")
    wrap(7,"Jmid=_local_parameter_jacobian","is_invertible_with_inverse(matrix(CC,Jmid))")
    wrap(8,"htm=_secant_jacobian_model.(evaluate_H(sys,x,t),Ref(t))")
    wrap(9,"R=[evaluate_taylor","original_Ymax=maximum(Y)")
    wrap(10,"hh=policy.full_hessian","collect(sys.p_end),sys.p_const...)")
    wrap(11,"L=Main.bounds_sw(hh,C,ids,CC,RR)")
    wrap(12,"hit=radius_search(RR,Y,Z,L,base,cap,rho)")
    @assert endswith(s,"\nend")
    s=replace(s,"skip(reason)="=>"allst=Main.phase_stamp(); try\n    skip(reason)=")
    chop(s;tail=3)*"finally; Main.end_phase_cost(1,allst); end\nend"
end
function bench_path(log,tag,P,pts,ref)
    GC.gc()
    m=@timed Base.invokelatest(prepared_path,P,pts)
    check(m.value)
    isnothing(ref) || @assert isequal(ref,m.value)
    log(tag,:path,1,m.time,m.bytes,m.gctime)
    m.value
end
function main_prepared()
    BLAS.set_num_threads(1)
    open(joinpath(@__DIR__,"posteriori_prepared_cost.csv"),"w") do io
        println(io,"run,phase,calls,seconds,julia_bytes,gc_seconds")
        log(args...)=(row=join(args,",");println(io,row);flush(io);println(row);flush(stdout))
        install_L(true,false;prefix_transform=s->rearrange_checks(s;first_only=true))
        P=prepare_cost(log,:first_setup)
        pts=fixed_points(P.sys)
        ref=bench_path(log,:first_path,P,pts,nothing)
        for i in 1:3
            bench_path(log,"warm_$i",P,pts,ref)
        end
        for i in 1:3
            GC.gc();prepare_cost(log,"rebuild_$i")
        end
        orig=Base.invokelatest(replay,P.sys,pts,true,nothing)
        @assert isequal(orig,ref)
        install_L(true,false;prefix_transform=instrument_switched)
        Base.invokelatest(prepared_path,P,pts[1:2])
        fill!(pns,0);fill!(pb,0);fill!(pc,0)
        bench_path(log,:profile,P,pts,ref)
        for (i,k) in pairs(phases)
            log(:profile,k,pc[i],pns[i]*1e-9,pb[i],"")
        end
        @assert pc[2]==pc[3]==pc[4]==34743
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && main_prepared()
