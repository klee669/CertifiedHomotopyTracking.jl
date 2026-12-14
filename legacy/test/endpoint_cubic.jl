using Test, CertifiedHomotopyTracking
const C = CertifiedHomotopyTracking
@testset "Endpoint Hermite on existing trace" begin
    @variables x p
    cc=AcbField(128)
    sys=make_edge_system(compile_edge_homotopy([x-p^3],[x],[p]),[cc(0)],[cc(1)])
    tr=[(t=t,x=[ComplexF64(t^3)]) for t in (0.,1.)]
    r=C.certify_hc_trace_adaptive_local_parameter(sys,tr;max_depth=0)
    @test r.success && only(r.boxes).method === :cubic
    @test contains(only(r.endpoint_region),cc(1))
    # Start this HC integration test away from the zero-velocity point p=0.
    public_sys=make_edge_system(compile_edge_homotopy([x-p^3],[x],[p]),[cc(1)],[cc(2)])
    rr=certify_posteriori(public_sys,[cc(1)];max_depth=4,max_step_size=Inf)
    @test rr.success && all(b->b.method === :cubic,rr.boxes)
    rs=certify_posteriori(public_sys,[cc(1)];local_parameter_method=:secant,max_depth=6)
    @test rs.success
    a=(t=0.,x=[cc(0)],v=C.AcbFieldElem[],radius=1e-8)
    b=(t=0.01,x=[cc(.01^3)],v=[cc(0)],radius=1e-8)
    row=C._secant_certificate(sys,a,b,7//8,1e-12,.1,nothing;cubic=true)
    @test !isnothing(row) && row.method === :secant
    sys=make_edge_system(compile_edge_homotopy([x^2-p],[x],[p]),[cc(0)],[cc(1)])
    for sign in (1,-1)
        tr=[(t=t^2,x=[ComplexF64(sign*t)]) for t in (1/8,1/4)]
        nodes=C._prepare_certified_trace_nodes(sys,C._prepare_trace_points(sys,tr;time_map=identity);
            node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
        lp=only(filter(l->l.index==1,C._local_parameter_candidates(sys,nodes...)))
        row=C._switched_secant(sys,nodes...,lp,C._weighted_secant_policy(sys;cubic=true);
            rho=7//8,tube_radius_floor=1e-12,max_radius=.1,residual_pieces=8)
        @test !isnothing(row) && row.method===:local_parameter_cubic && row.endpoint_enclosure.both && row.projection_regular
    end
    sys=make_edge_system(compile_edge_homotopy([x^3-p],[x],[p]),[cc(-1)],[cc(1)])
    tr=[(t=0.,x=[-1.0+0im]),(t=1.,x=[1.0+0im])]
    @test !C.certify_hc_trace_adaptive_local_parameter(sys,tr;local_parameter_method=:weighted_cubic,max_depth=0).success
end
