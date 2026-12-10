# Package-cache experiment, unrelated to GL11 inputs.
@compile_workload begin
    let
        @variables x y t u
        edge=compile_edge_homotopy([x^2-1-t/8, y-x+t*u/16],[x,y],[t];const_vars=[u])
        cc=AcbField(256)
        sys=make_edge_system(edge,[cc(0)],[cc(1)],[cc(0,1)])
        start=_refine_start_for_hc_trace(sys,[cc(1),cc(1)],0;radius=1e-8,tau=.125)
        hom=posteriori_hc_homotopy(prepare_posteriori_tracker(sys))
        tr=collect_hc_trace(hom,ComplexF64.(start))
        @assert tr.success
        p=first(_prepare_trace_points(sys,tr.trace;time_map=_posteriori_default_time_map(sys.source)))
        @assert _certify_trace_node(sys,(t=Rational{BigInt}(p.t),x=p.x);
             node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)!==nothing
    end
end
