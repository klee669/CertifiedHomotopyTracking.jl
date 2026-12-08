@variables x a unit_i
vs=[x]
F=[( x - 1 ) * ( x - 2 ) * ( x - 3 ) * ( x - 4 ) * ( x - 5 ) * ( x - 6 ) * ( x - 7 ) * ( x - 8 ) * ( x - 9 ) * ( x - 10 ) * ( x - 11 ) * ( x - 12 ) * ( x - 13 ) * ( x - 14 ) * ( x - 15 ) * ( x - 16 ) * ( x - 17 ) * ( x - 18 ) * ( x - 19 ) * ( x - 20 ) + a * x ^ 19]
sys=CH.make_edge_system(CH.compile_edge_homotopy(F,vs,[a];const_vars=[unit_i]),[C(0)],[C(( 0 ) + ( 1 // 8388608 ) * C(0,1))],[C(0,1)])
