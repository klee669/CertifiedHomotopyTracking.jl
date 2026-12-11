function make_system(cc)
@variables x0 x1 x2 x3 t unit_i
vs=[x0,x1,x2,x3]; F=[((((3 - (2 * x0)) * x0) - (2 * x1)) + t),(((((3 - (2 * x1)) * x1) - x0) - (2 * x2)) + t),(((((3 - (2 * x2)) * x2) - x1) - (2 * x3)) + t),((((3 - (2 * x3)) * x3) - x2) + t)]
c=Reuse.compile_edge_homotopy(F,vs,[t];const_vars=[unit_i])
Reuse.make_edge_system(c,[cc(0)],[cc(1)],[cc(0,1)]),[cc(0),cc(0),cc(0),cc(0)]
end
