using Test, CertifiedHomotopyTracking

@testset "Strict radius sublevel decisions" begin
    rr=parent(real(AcbField(128)(1)))
    q=CertifiedHomotopyTracking._qstar_radius_decision
    # Scalar optimum min(1/r+r)=2 at r=1.
    scalar(rho)=q(rr,[1.],zeros(1,1),ones(1,1,1),[0.125],2.,rho)
    @test scalar(2.1).status===:feasible
    @test scalar(1.5).status===:infeasible
    @test scalar(2.).status!==:feasible
    # A shared radius cannot pass both rows; changing relative widths can.
    Y=[.01,.1]; Z=[0. .05; 2. 0.]; L=zeros(2,2,2)
    out=q(rr,Y,Z,L,[.001,.001],2.,7//8)
    @test out.status===:feasible
    @test all((Y+Z*out.hit.r).< (7/8).*out.hit.r)
    @test q(rr,Y,Z,L,[.001,.001],.05,7//8).status===:infeasible
    @test q(rr,Y,Z,L,[.001,.001],2.,7//8;iterations=0).status===:undecided
end

@testset "Weighted secant and local parameter before subdivision" begin
    cht=CertifiedHomotopyTracking
    @variables x p
    cc=AcbField(128)
    for (f,u,v,method) in ((x-p,0,1,:secant),(x^2-p,1//8,1//4,:local_parameter_secant),
            (x^2-p,-1//8,-1//4,:local_parameter_secant))
        sys=make_edge_system(compile_edge_homotopy([f],[x],[p]),[cc(0)],[cc(1)])
        trace=[(t=Float64(u^2),x=[ComplexF64(u)]),(t=Float64(v^2),x=[ComplexF64(v)])]
        res=cht.certify_hc_trace_adaptive_local_parameter(sys,trace;
            local_parameter_method=:weighted_switch,max_depth=0,store_boxes=:full)
        @test res.success
        res.success || @info "unresolved test segment" res.failed_segments
        if res.success
            box=only(res.boxes)
            @test box.method===method && box.depth==0
            @test box.local_parameter.name===(method===:secant ? :t : :x_re)
            if method!==:secant
                @test box.endpoint_enclosure.both && box.projection_regular
                @test length(box.coordinate_radii)==2
            end
        end
    end
    # s=x gives an excellent graph t=x^3, but not a regular t-lift
    # across zero. A change of parameter must not bypass that test.
    sys=make_edge_system(compile_edge_homotopy([x^3-p],[x],[p]),[cc(-1)],[cc(1)])
    res=cht.certify_hc_trace_adaptive_local_parameter(sys,
        [(t=0.,x=[-1.0+0im]),(t=1.,x=[1.0+0im])];local_parameter_method=:weighted_switch,max_depth=0)
    @test !res.success
    # At zero the complex spatial derivative vanishes. Even the switched
    # real Jacobian is singular: fixing Re(x) leaves the Im(x) kernel.
    coords=(-1/8,1/8)
    nodes=cht._prepare_certified_trace_nodes(sys,cht._prepare_trace_points(sys,
        [(t=(u^3+1)/2,x=[ComplexF64(u)]) for u in coords];time_map=identity);
        node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
    sx=only(filter(l->l.index==1,cht._local_parameter_candidates(sys,nodes...)))
    for opts in ((;projection_pieces=16),(;projection_pieces=16,projection_determinant=(v,t)->3v[1]^2),
            (;holomorphic_spatial=true))
        why=Ref(:none)
        row=cht._switched_secant(sys,nodes...,sx,cht._weighted_secant_policy(sys);
            rho=7//8,tube_radius_floor=1e-12,max_radius=.1,reject=r->(why[]=r),opts...)
        @test isnothing(row) && why[]===:midpoint_inverse
    end

    # Imaginary active coordinate; the unknown time has a nonzero t-t
    # derivative, even though the original equations are polynomial in p.
    sys=make_edge_system(compile_edge_homotopy([x^2+p+p^2],[x],[p]),[cc(0)],[cc(1)])
    a,b=1/64,1/32
    points=[(t=t,x=[ComplexF64(im*sqrt(t+t^2))]) for t in (a,b)]
    ns=cht._prepare_certified_trace_nodes(sys,cht._prepare_trace_points(sys,points;time_map=identity);
        node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
    lp=only(filter(l->l.index==2,cht._local_parameter_candidates(sys,ns...)))
    row=cht._switched_secant(sys,ns...,lp,cht._weighted_secant_policy(sys);
        rho=7//8,tube_radius_floor=1e-12,max_radius=.1)
    @test !isnothing(row)
    if !isnothing(row)
        @test row.projection_regular && row.krawczyk_norm < 7//8
        @test row.coordinate_radii[end]>0 && row.local_parameter.index==2
    end
    for opt in ((;residual_pieces=8),(;projection_pieces=16),(;holomorphic_spatial=true))
        hit=cht._switched_secant(sys,ns...,lp,cht._weighted_secant_policy(sys);
            rho=7//8,tube_radius_floor=1e-12,max_radius=.1,opt...)
        @test !isnothing(hit) && hit.projection_regular && hit.endpoint_enclosure.both
    end
end
