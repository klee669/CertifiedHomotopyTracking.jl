using CertifiedHomotopyTracking

@variables x y t
H = compile_homotopy([x^2 - 1 - t, y + x], [x, y], t)
pt = [1, -1]
plan = prepare_certifier(H; precision=128);

trace = collect_hc_trace(plan, pt);
trace.success
length(trace.trace)
first(trace.trace)

post = certify_posteriori(plan, pt; trace, store_boxes=true)
post.statistics
post.links
first(path_boxes(post))
solution(post)

# Compare with the unmerged chain on precisely the same trace.
unmerged = certify_posteriori(plan, pt; trace, coarsen=false)
unmerged.statistics

# Uncomment to draw the tubes' enclosures and the numerical trace.
# export_path_tikz(post, "path.tex"; axes=(:t, 1, 2), show_trace=true)
