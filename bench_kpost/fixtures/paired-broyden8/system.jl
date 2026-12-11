function make_system(cc)
@variables x0 x1 x2 x3 x4 x5 x6 x7 t unit_i
vs=[x0,x1,x2,x3,x4,x5,x6,x7]; F=[((((3 - (2 * x0)) * x0) - (2 * x1)) + t),(((((3 - (2 * x1)) * x1) - x0) - (2 * x2)) + t),(((((3 - (2 * x2)) * x2) - x1) - (2 * x3)) + t),(((((3 - (2 * x3)) * x3) - x2) - (2 * x4)) + t),(((((3 - (2 * x4)) * x4) - x3) - (2 * x5)) + t),(((((3 - (2 * x5)) * x5) - x4) - (2 * x6)) + t),(((((3 - (2 * x6)) * x6) - x5) - (2 * x7)) + t),((((3 - (2 * x7)) * x7) - x6) + t)]
c=Reuse.compile_edge_homotopy(F,vs,[t];const_vars=[unit_i])
Reuse.make_edge_system(c,[cc(0)],[cc(1)],[cc(0,1)]),[cc(0),cc(0),cc(0),cc(0),cc(0),cc(0),cc(0),cc(0)]
end
