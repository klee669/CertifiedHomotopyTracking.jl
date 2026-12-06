include("seed4_coordinates.jl")

function qreplay(sys,ns,p,mode;limit=8)
    calls=0; infeasible=0; undecided=0
    function search(RR,Y,Z,L,base,hi,rho;kwargs...)
        calls+=1
        if mode===:growth
            return CHT._positive_radius_search(RR,Y,Z,L,base,hi,rho;growth=1.005)
        end
        d=CHT._qstar_radius_decision(RR,Y,Z,L,base,hi,rho)
        infeasible+=d.status===:infeasible
        undecided+=d.status===:undecided
        d.hit
    end
    witness=(c,h)->CHT._weighted_secant_witness(c,h;radius_search=search)
    function switched(S,a,b)
        for lp in CHT._local_parameter_candidates(S,a,b)
            lp.name===:t && continue
            row=CHT._switched_secant(S,a,b,lp,p;rho=7//8,tube_radius_floor=1e-12,
                max_radius=.1,residual_pieces=8,holomorphic_spatial=true,radius_search=search)
            isnothing(row) || return row
        end
        nothing
    end
    splits=0; unresolved=0; accepted=0; visits=0; covered=0.; prefix=Float64(first(ns).t); max_depth=0
    function visit(a,b,d)
        visits+=1
        max_depth=max(max_depth,d)
        if weighted_job!(NamedTuple[],sys,a,b,p.hessian,0,0;witness,switch_parameter=switched)
            accepted+=1
            covered+=Float64(b.t-a.t)
            Float64(a.t)==prefix && (prefix=Float64(b.t))
        elseif d==limit
            unresolved+=1
        else
            mid=CHT._local_parameter_midpoint_point(sys,a,b;midpoint_policy=:secant_first,
                node_refinement_radius=1e-8,tau=.125)
            if isnothing(mid)
                unresolved+=1
            else
                splits+=1
                visit(a,mid,d+1); visit(mid,b,d+1)
            end
        end
    end
    for i in 1:length(ns)-1
        visit(ns[i],ns[i+1],0)
    end
    @assert accepted+unresolved==length(ns)-1+splits
    @assert visits==length(ns)-1+2splits
    (;ok=unresolved==0,accepted,splits,unresolved,covered,prefix,calls,infeasible,undecided,max_depth)
end

function compare_q(m)
    hc=Ref(0.)
    sys,_,tr,_=seed4(m;build_mapped=false,hc_seconds=hc)
    prep=@elapsed begin
        pts=CHT._prepare_trace_points(sys,tr;time_map=CHT._posteriori_default_time_map(sys.source))
        ns=CHT._prepare_certified_trace_nodes(sys,pts;node_refinement_radius=1e-8,tau=.125,
            diagnostics=nothing,compact=true)
        p=CHT._weighted_secant_policy(sys)
    end
    @assert first(ns).t==0 && last(ns).t==1
    modes=m==5 ? (:qstar,:growth) : (:growth,:qstar)
    for mode in modes
        qreplay(sys,ns[1:2],p,mode;limit=1)
    end
    println((;m,edges=length(ns)-1,hc=hc[],prep));flush(stdout)
    for mode in modes
        GC.gc()
        seconds=@elapsed res=qreplay(sys,ns,p,mode)
        println((;m,mode,seconds,res...));flush(stdout)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && foreach(compare_q,isempty(ARGS) ? (3,5,7) : parse.(Int,ARGS))
