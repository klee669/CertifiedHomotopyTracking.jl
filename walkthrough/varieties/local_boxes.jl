using CertifiedHomotopyTracking

# A regular point on a circle.
@variables x y z
curve = variety_system([x^2 + y^2 - 1], [x, y])
pt = [1, 0]
evaluate_system(curve, pt)
jacobian_system(curve, pt)

frame = CertifiedHomotopyTracking.local_tangent_normal_frame(curve, pt)
frame.dim
frame.tangent
frame.normal
passed, bound = krawczyk_test(curve, pt, frame, 1e-3, 1e-3)

# Move slightly off the curve and refine a normal box.
box = refine_moore_box(curve, [1.0, 1e-8], 1e-3)
box.success
box.center
box.normal_radius

arc = certified_variety_approximation(curve, pt; tangent_radius=1e-3, normal_radius=1e-3, max_boxes=5);
length(arc.boxes)
first(arc.boxes)

# The same construction with two tangent directions.
sphere = variety_system([x^2 + y^2 + z^2 - 1], [x, y, z])
p = [1, 0, 0]
jacobian_system(sphere, p)
patch = certified_variety_approximation(sphere, p; tangent_radius=1e-3, normal_radius=1e-3, max_boxes=7);
length(patch.boxes)
patch.rejected

conic = variety_system([x^2 + (1+2im)*y^2 - 1], [x, y])
evaluate_system(conic, pt)
jacobian_system(conic, pt)
