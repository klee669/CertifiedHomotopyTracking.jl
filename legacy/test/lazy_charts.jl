@testset "Lazy projective charts" begin
    CH = CertifiedHomotopyTracking
    @variables x y t
    f = [x^2+y-t, y^2-x+1]
    c = compile_homotopy(f,[x,y],t;projective=true)
    ready(i) = !isnothing(@atomic :acquire c.chart_func_H[i].slot.evaluators)
    @test !any(ready,1:3)
    cc = AcbField(128)
    xx = [cc(2),cc(3)]
    # Race the first H, J and dt calls on the same non-default chart.
    jobs = [Threads.@spawn fs[2](xx,cc(0)) for fs in
            (c.chart_func_H,c.chart_func_Jx,c.chart_func_dt)]
    vals = fetch.(jobs)
    @test ready.(1:3)==[false,true,false]
    @test vals[1]==[cc(7),cc(11)]  # homogeneous [2,1,3]
    functions = CH._chart_functions(c.chart_func_H[2].slot)
    @test CH._chart_functions(c.chart_func_dt[2].slot) === functions
    @variables u0
    vs=[u0,x,y]
    h=CH.homogenize_system(f,[x,y],u0)
    for i in 1:3
        old = CH._build_projective_chart(h,vs,t,[],i)
        for (j,fs) in enumerate((c.chart_func_H,c.chart_func_Jx,c.chart_func_dt))
            @test fs[i](xx,cc(1))==old[j](xx,cc(1))
        end
    end
    @test all(ready,1:3)
end
