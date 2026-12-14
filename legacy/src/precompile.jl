using PrecompileTools: @compile_workload

# Exercise evaluator construction, without tracing or certifying any path.
@compile_workload begin
    let
        @variables x y t u
        q = big"17" // big"29"
        f = [x^2 + (q + u)*t*x*y - y, (1 - t)*x + q*u*y^2 - 1]
        edge = compile_edge_homotopy(f, [x, y], [t]; const_vars=[u])
        cc = AcbField(256)
        make_edge_system(edge, [cc(0)], [cc(1)], [cc(0, 1)])
    end
end
