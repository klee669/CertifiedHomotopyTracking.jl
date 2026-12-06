include("seed4_qstar.jl")

function zlower(R,Z)
    n=size(Z,1)
    v=ones(n)
    for _ in 1:32
        v=v+Z*v; v/=maximum(v)
    end
    minimum(Float64(sum(R(Z[i,j])*R(v[j]) for j in 1:n)/R(v[i]),RoundDown) for i in 1:n)
end

# Prove a reduced positive majorant impossible, or verify a witness for it.
# Removing any term is diagnostic only; never accept it as a path certificate.
function reduced(R,Y,Z,L,base,cap,rho)
    h=CHT._positive_radius_search(R,Y,Z,L,base,cap,rho;growth=1.005)
    !isnothing(h) && return :fits
    w=copy(base); n=length(w)
    for _ in 1:100
        v=R.(w)
        f=[(R(Y[i])+sum(R(Z[i,j])*v[j] for j in 1:n)+
            sum(R(L[i,j,k])*v[j]*v[k] for j in 1:n,k in 1:n))/R(rho) for i in 1:n]
        next=max.(w,Float64.(f,RoundDown))
        maximum(next)>cap && return :impossible
        next==w && break
        w=next
    end
    :unknown
end

function diagnose(sys,a,b,p)
    function report(s,R,Y,Z,L,base,cap,rho)
        n=length(Y); zY=zero(Y); zZ=zero(Z); zL=zeros(n,n,n)
        check(y,z,l)=reduced(R,y,z,l,base,cap,rho)
        # Lower bound for max_i (Z*r)_i/r_i for every positive r:
        # Z*v >= k*v implies spectral radius(Z)>=k for this nonnegative matrix.
        k=zlower(R,Z)
        println((;s,Z_lower=k,Y_over_cap=maximum(Y)/cap,Y=check(Y,zZ,zL),
            Z=check(zY,Z,zL),YZ=check(Y,Z,zL),
            L=isnothing(L) ? missing : check(zY,zZ,L),
            YL=isnothing(L) ? missing : check(Y,zZ,L),ZL=isnothing(L) ? missing : check(zY,Z,L),
            full=isnothing(L) ? missing : check(Y,Z,L)))
        nothing
    end
    for lp in CHT._local_parameter_candidates(sys,a,b)
        callback=(R,Y,Z,L,f,h,r;kwargs...)->report(lp.name,R,Y,Z,L,f,h,r)
        if lp.name===:t
            weighted_job!(NamedTuple[],sys,a,b,p.hessian,0,0;
                witness=(c,h)->CHT._weighted_secant_witness(c,h;radius_search=callback))
        else
            CHT._switched_secant(sys,a,b,lp,p;rho=7//8,tube_radius_floor=1e-12,max_radius=.1,
                residual_pieces=8,holomorphic_spatial=true,radius_search=callback,
                on_linear_reject=(R,Y,Z,f,h,r)->report(lp.name,R,Y,Z,nothing,f,h,r))
        end
    end
end

# Use only the observed endpoint displacement to propose a triangular map.
# Round the slope to a Gaussian dyadic so the inverse map is exact.
function compile_seed4_shear(m=5)
    @variables u v z l a b d cr
    # c can be complex; pass as a constant parameter with equal endpoints.
    g=cr
    S=(1+g^2)*u^2+2g*u*v+v^2
    F=[2*(u-a)-2m*l*S^(m-1)*u,2*(v-b)-2m*l*S^(m-1)*v,2*(z-d)+4l*z^3,z^4-S^m]
    compile_edge_homotopy(F,[u,v,z,l],[a,b,d,cr])
end

function shear_edge(sys,ns,compiled=compile_seed4_shear();verbose=true)
    CC=sys.CC
    dx,dy=(ComplexF64.(ns[2].x-ns[1].x))[1:2]
    swap=abs(dy)>abs(dx)
    slope=iszero(dx) && iszero(dy) ? 0im : swap ? dx/dy : dy/dx
    c=Complex(round(real(slope)*1024),round(imag(slope)*1024))/1024
    mapv(w)=begin
        i,j=swap ? (2,1) : (1,2)
        [w[i],w[j]-c*w[i],w[3:end]...]
    end
    Ssys=make_edge_system(compiled,[mapv(sys.p_start);CC(c)],[mapv(sys.p_end);CC(c)])
    verbose && println((;swap,c))
    Ssys,mapv
end

function leaf_census(sys,ns,p)
    best=Float64[]
    function visit(a,b,d)
        if d<8
            mid=CHT._local_parameter_midpoint_point(sys,a,b;midpoint_policy=:secant_first,
                node_refinement_radius=1e-8,tau=.125)
            visit(a,mid,d+1); visit(mid,b,d+1)
            return
        end
        bounds=Float64[]
        measure(R,Z)=(push!(bounds,zlower(R,Z)); nothing)
        callback=(R,Y,Z,L,f,h,r;kwargs...)->measure(R,Z)
        for s in CHT._local_parameter_candidates(sys,a,b)
            if s.name===:t
                weighted_job!(NamedTuple[],sys,a,b,p.hessian,0,0;
                    witness=(c,h)->CHT._weighted_secant_witness(c,h;radius_search=callback))
            else
                CHT._switched_secant(sys,a,b,s,p;rho=7//8,tube_radius_floor=1e-12,max_radius=.1,
                    residual_pieces=8,holomorphic_spatial=true,radius_search=callback,
                    on_linear_reject=(R,Y,Z,f,h,r)->measure(R,Z))
            end
        end
        @assert length(bounds)==9
        push!(best,minimum(bounds))
    end
    visit(ns...,0)
    println((;leaves=length(best),all_nine_Z_obstruct=count(>=(7/8),best),extrema=extrema(best)))
end

function run_edge(i=34)
    sys,uv,tr,T=seed4(5)
    pts=CHT._prepare_trace_points(sys,tr;time_map=CHT._posteriori_default_time_map(sys.source))
    # Restrict trace and all certification work to one original HC interval.
    pair=pts[i:i+1]
    ns=CHT._prepare_certified_trace_nodes(sys,pair;node_refinement_radius=1e-8,tau=.125,
        diagnostics=nothing,compact=true)
    p=CHT._weighted_secant_policy(sys)
    "--census" in ARGS && return leaf_census(sys,ns,p)
    println((;i,a=first(ns).t,b=last(ns).t));flush(stdout)
    result=qreplay(sys,ns,p,:growth)
    println((;coordinates=:original,result));flush(stdout)
    @assert result.splits==255
    a,b=ns
    for d in 0:8
        if d in (0,4,8)
            println((;original_depth=d,a=a.t,b=b.t));diagnose(sys,a,b,p);flush(stdout)
        end
        d==8 && break
        b=CHT._local_parameter_midpoint_point(sys,a,b;midpoint_policy=:secant_first,
            node_refinement_radius=1e-8,tau=.125)
    end
    shear,M=shear_edge(sys,ns)
    for (tag,S,mapv) in ((:trace_shear,shear,M),(:factored_uv,uv,T))
        mapped=[(t=q.t,x=mapv(q.x)) for q in pair]
        nodes=CHT._prepare_certified_trace_nodes(S,mapped;node_refinement_radius=1e-8,tau=.125,
            diagnostics=nothing,compact=true)
        @assert all(node_link(sys,S,a,b,mapv) for (a,b) in zip(ns,nodes))
        result=qreplay(S,nodes,CHT._weighted_secant_policy(S),:growth)
        println((;coordinates=tag,result));flush(stdout)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && run_edge()
