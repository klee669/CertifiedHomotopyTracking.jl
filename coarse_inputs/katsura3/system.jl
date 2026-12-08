@variables x0 x1 x2 x3 t unit_i
vs=[x0,x1,x2,x3]
F=[( x0 + 2 * x1 + 2 * x2 + 2 * x3 - 1 ) - ( 1 - t ) * ( (big"11"//big"8") + ( - (big"1"//big"8") ) * unit_i ),
( x3 * x3 + x2 * x2 + x1 * x1 + x0 * x0 + x1 * x1 + x2 * x2 + x3 * x3 - x0 ) - ( 1 - t ) * ( (big"11"//big"16") + ( - (big"9"//big"32") ) * unit_i ),
( x2 * x3 + x1 * x2 + x0 * x1 + x1 * x0 + x2 * x1 + x3 * x2 - x1 ) - ( 1 - t ) * ( (big"15"//big"32") + ( (big"5"//big"32") ) * unit_i ),
( x1 * x3 + x0 * x2 + x1 * x1 + x2 * x0 + x3 * x1 - x2 ) - ( 1 - t ) * ( - (big"3"//big"64") + ( - (big"1"//big"4") ) * unit_i )]
sys=CH.make_edge_system(CH.compile_edge_homotopy(F,vs,[t];const_vars=[unit_i]),[C(0)],[C(1)],[C(0,1)])
