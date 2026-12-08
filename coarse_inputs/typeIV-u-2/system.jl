@variables x a unit_i
vs=[x]
F=[x ^ 2 + a + 1]
sys=CH.make_edge_system(CH.compile_edge_homotopy(F,vs,[a];const_vars=[unit_i]),[C(1)],[C(( 5404319552844595 // 18014398509481984 ) + ( 8106479329266893 // 9007199254740992 ) * C(0,1))],[C(0,1)])
