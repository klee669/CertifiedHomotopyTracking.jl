@variables x a unit_i
vs=[x]
F=[( x - 1 ) * ( x - 2 ) * ( x - 3 ) * ( x - 4 ) * ( x - 5 ) * ( x - 6 ) * ( x - 7 ) * ( x - 8 ) + a * x ^ 7]
sys=CH.make_edge_system(CH.compile_edge_homotopy(F,vs,[a];const_vars=[unit_i]),[C(0)],[C(( 0 ) + ( 1 // 8388608 ) * C(0,1))],[C(0,1)])
