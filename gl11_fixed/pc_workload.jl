# Installed only in the experimental package copy.
using PrecompileTools: @compile_workload
function _precompile_small_edge()
    @variables x y t u
    q=big"17"//big"29"
    f=[x^2 + (q+u)*t*x*y-y, (1-t)*x + q*u*y^2-1]
    c=compile_edge_homotopy(f,[x,y],[t];const_vars=[u])
    cc=AcbField(256)
    make_edge_system(c,[cc(0)],[cc(1)],[cc(0,1)])
    nothing
end
@compile_workload begin
    _precompile_small_edge()
end
