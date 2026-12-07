# julia --threads=1 --project=/path/to/CertifiedHomotopyTracking.jl posteriori_cse_compare.jl
include(joinpath(dirname(Base.active_project()),"benchmark","seed4_trace_shear_path.jl"))
using LinearAlgebra, SHA
import Symbolics

mutable struct PClock
    ns::Vector{UInt64}
    calls::Vector{Int}
end
PClock()=PClock(zeros(UInt64,3),zeros(Int,3))
measure(::Nothing,i,f,args...;kw...)=f(args...;kw...)
function measure(c::PClock,i,f,args...;kw...)
    t=time_ns(); v=f(args...;kw...); c.ns[i]+=time_ns()-t;c.calls[i]+=1;v
end

function jac_only(comp,cse,clock)
    src=comp.source; @assert !src.projective && isempty(src.const_vars)
    raw=if cse
        n=length(src.parameters)
        @variables t_var p_starts[1:n] p_ends[1:n]
        paths=Dict(p=>((1-t_var)*p_starts[i]+t_var*p_ends[i]) for (i,p) in enumerate(src.parameters))
        H=[Symbolics.substitute(f,paths) for f in src.equations]
        J=Symbolics.jacobian(H,src.variables)
        Symbolics.build_function(J,src.variables,t_var,p_starts...,p_ends...;expression=Val{false},cse=true)[1]
    else
        comp.func_Jx
    end
    function jac(x,t,pars...)
        if t isa CHT.TaylorModel3
            return measure(clock,1,raw,x,t,pars...)
        end
        comp.func_Jx(x,t,pars...)
    end
    CHT.CompiledHomotopy((s===:func_Jx ? jac : getproperty(comp,s) for s in fieldnames(typeof(comp)))...)
end

# Same recursion and candidate order as qreplay(:growth); retain each leaf for comparison.
function replay_edge(S,ns,policy,clock)
    T=typeof(ns[1].t)
    leaves=Tuple{T,T,Int,Bool}[]
    search(R,Y,Z,L,base,hi,rho;kwargs...)=measure(clock,3,CHT._positive_radius_search,R,Y,Z,L,base,hi,rho;growth=1.005)
    witness=(c,h)->CHT._weighted_secant_witness(c,h;radius_search=search)
    function switched(sys,a,b)
        for lp in CHT._local_parameter_candidates(sys,a,b)
            lp.name===:t && continue
            row=CHT._switched_secant(sys,a,b,lp,policy;rho=7//8,tube_radius_floor=1e-12,
                max_radius=.1,residual_pieces=8,holomorphic_spatial=true,radius_search=search)
            isnothing(row) || return row
        end
        nothing
    end
    function visit(a,b,d)
        ok=weighted_job!(NamedTuple[],S,a,b,policy.hessian,0,0;witness,switch_parameter=switched)
        if !ok && d<8
            mid=CHT._local_parameter_midpoint_point(S,a,b;midpoint_policy=:secant_first,node_refinement_radius=1e-8,tau=.125)
            if !isnothing(mid)
                visit(a,mid,d+1);visit(mid,b,d+1);return
            end
        end
        push!(leaves,(a.t,b.t,d,ok))
        nothing
    end
    visit(ns[1],ns[2],0)
    @assert first(leaves)[1]==ns[1].t && last(leaves)[2]==ns[2].t
    @assert all(leaves[i][2]==leaves[i+1][1] for i=1:length(leaves)-1)
    leaves
end

function replay(sys,pts,cse,clock)
    original=CHT._prepare_certified_trace_nodes(sys,pts;node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
    comp=jac_only(compile_seed4_shear(5),cse,clock)
    firstsys,_=shear_edge(sys,original[1:2],comp;verbose=false)
    p=CHT._weighted_secant_policy(firstsys)
    h=(args...)->measure(clock,2,p.hessian,args...)
    full=(args...)->measure(clock,2,p.full_hessian,args...)
    policy=CHT._WeightedSecantPolicy(h,full)
    map(1:length(pts)-1) do i
        S,M=shear_edge(sys,original[i:i+1],comp;verbose=false)
        pair=[(t=pt.t,x=M(pt.x)) for pt in pts[i:i+1]]
        ns=CHT._prepare_certified_trace_nodes(S,pair;node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
        links=[node_link(sys,S,o,n,M) for (o,n) in zip(original[i:i+1],ns)]
        (;leaves=replay_edge(S,ns,policy,clock),links)
    end
end

function run_comparison()
    BLAS.set_num_threads(1)
    sys,_,tr,_=seed4(5;build_mapped=false)
    pts=CHT._prepare_trace_points(sys,tr;time_map=CHT._posteriori_default_time_map(sys.source))
    @assert length(pts)==40 && pts[1].t==0 && pts[end].t==1
    file=joinpath(@__DIR__,"posteriori_seed4_m5_points.csv")
    open(file,"w") do io
        for p in pts
            println(io,join((p.t,[Float64(u) for z in p.x for u in (real(z),imag(z))]...),","))
        end
    end
    println("Trace SHA256 ",bytes2hex(sha256(read(file))));flush(stdout)
    reference=Dict()
    for cse in (false,true), c in (nothing,PClock())
        replay(sys,pts[1:2],cse,c)
    end
    for (pass,cse,clock) in ((1,false,nothing),(1,true,nothing),(2,true,nothing),(2,false,nothing),
                             (3,false,PClock()),(3,true,PClock()))
        GC.gc()
        result=@timed replay(sys,pts,cse,clock)
        rows=result.value
        haskey(reference,cse) && @assert reference[cse]==rows
        reference[cse]=rows
        counts=[count(last,r.leaves) for r in rows]
        splits=[length(r.leaves)-1 for r in rows]
        failures=sum(length(r.leaves)-n for (r,n) in zip(rows,counts))
        println((;pass,cse,seconds=result.time,bytes=result.bytes,gc=result.gctime,links=sum(r->count(r.links),rows),
            failures,boxes=sum(counts),splits=sum(splits),depth=maximum(maximum(v->v[3],r.leaves) for r in rows),counts))
        if !isnothing(clock)
            println((;cse,phase_seconds=clock.ns./1e9,phase_calls=clock.calls))
        end
        if haskey(reference,!cse)
            println("Different edge trees: ",findall(i->reference[true][i].leaves!=reference[false][i].leaves,eachindex(rows)))
        end
        flush(stdout)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run_comparison()
