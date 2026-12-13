using CertifiedHomotopyTracking
import HomotopyContinuation as HC

# Lines on the type 6 family. The last four equations fix the line coordinates.
@variables a_1 a_2 b_1 b_2 c_1 c_2 d_1 d_2 alpha
f  = [
    a_1^3+b_1^3+c_1^3+alpha*a_1*c_1*d_1+alpha*b_1*c_1*d_1+d_1^3,
    3*a_1^2*a_2 + 3*b_1^2*b_2 + 3*c_1^2*c_2 + alpha*a_2*c_1*d_1 + alpha*b_2*c_1*d_1 +
     alpha*a_1*c_2*d_1 + alpha*b_1*c_2*d_1 + alpha*a_1*c_1*d_2 + alpha*b_1*c_1*d_2 + 3*d_1^2*d_2,
    3*a_1*a_2^2 + 3*b_1*b_2^2 + 3*c_1*c_2^2 + alpha*a_2*c_2*d_1 + alpha*b_2*c_2*d_1 +
     alpha*a_2*c_1*d_2 + alpha*b_2*c_1*d_2 + alpha*a_1*c_2*d_2 + alpha*b_1*c_2*d_2 + 3*d_1*d_2^2,
    a_2^3+b_2^3+c_2^3+alpha*a_2*c_2*d_2+alpha*b_2*c_2*d_2+d_2^3,
    2.911589*a_1-.48565*a_2-.523357*b_1-.646118*b_2+.30993*c_1+.36067*c_2+.0452546*d_1+.429238*d_2+.0146597,
    .896976*a_1+.138818*a_2+.707287*b_1-.0657292*b_2+.26806*c_1+.866177*c_2+.18616*d_1+.896809*d_2+.417192,
    .473248*a_1+.643963*a_2+.12494*b_1+.520899*b_2+.576117*c_1+.486441*c_2+.384317*d_1+.552473*d_2+.18095,
    .779979*a_1+.443068*a_2+.901413*b_1+2.349995*b_2+.283387*c_1+.646477*c_2+.549256*d_1+.135106*d_2+.569817
    ];
x_vars = [a_1, a_2, b_1, b_2, c_1, c_2, d_1, d_2]
compiled = compile_edge_homotopy(f, x_vars, [alpha])

# Obtain the starting lines from the same equations in the same variable order.
bp = [0]
fiber = posteriori_hc_system(prepare_posteriori_tracker(compiled))
numerical = HC.solve(fiber; target_parameters=ComplexF64.(bp),
                     start_system=:total_degree, seed=UInt32(42), show_progress=false)
starts = HC.solutions(numerical; only_nonsingular=true)
length(starts)
first(starts)

points = [[-100+200im], [-100-200im], [100im], [100], [-100im]]
# Each pair of outer vertices defines a triangle with the base vertex.
vertices = [vertex(bp, starts); vertex.(points)]
edges = build_edges(vertices, [(1,2), (2,3), (3,1), (1,4), (4,5), (5,1), (1,6), (6,5)])
result = solve_monodromy(compiled, vertices, edges; max_roots=27, posteriori_options=(; max_depth=16))

result.success
result.diagnostics
perms = get_permutations(27, result)
G = build_gap_group(27, result)
GAP.Globals.Size(G)
GAP.Globals.StructureDescription(G)
galois_width(G)
