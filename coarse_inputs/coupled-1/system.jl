@variables x y a b unit_i
vs=[x,y]
F=[x ^ 2 + a * y - 1,
y ^ 2 + b * x - 1]
sys=CH.make_edge_system(CH.compile_edge_homotopy(F,vs,[a,b];const_vars=[unit_i]),[C(0),C(0)],[C(( 1 // 2 ) + ( 1 // 2 ) * C(0,1)),C(( 3 // 4 ) - ( 1 // 4 ) * C(0,1))],[C(0,1)])
