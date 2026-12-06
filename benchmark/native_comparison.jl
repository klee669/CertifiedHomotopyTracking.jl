include("seed4_trace_shear_path.jl")
using LinearAlgebra
BLAS.set_num_threads(1)

function measure(warmup)
    hc = Ref(0.0)
    out = Ref{Any}()
    sys, _, trace, _ = seed4(5; build_mapped=false, hc_seconds=hc, hc_result=out)
    @assert out[].success
    # All six binary64 components must equal the exact dyadics in the Rust fixture.
    expected = [(-2686384388934895/2.0^52, 1807328727607305/2.0^51),
        (-7156750878902503/2.0^53, -2734527165340241/2.0^52),
        (5016216495548121/2.0^53, -7481123611089287/2.0^53)]
    @assert all(z == sys.CC(re, im) for (z, (re, im)) in zip(sys.p_end, expected))
    pts = CHT._prepare_trace_points(sys, trace; time_map=CHT._posteriori_default_time_map(sys.source))
    @assert first(pts).t == 0 && last(pts).t == 1
    if warmup
        shear_path(sys, pts[1:2]; verbose=false)
        return
    end
    elapsed = @elapsed r = shear_path(sys, pts; verbose=false, stop_on_failure=true)
    println((; hc_seconds=hc[], hc_accepted=out[].accepted_steps, hc_rejected=out[].rejected_steps,
        certificate_seconds=elapsed, r.ok, r.prefix, r.edges, r.boxes, r.splits, r.depth, r.checks))
    @assert r.ok && r.prefix == 1 && r.edges == length(pts)-1 && r.checks == 2*r.edges && r.unresolved == 0
end

measure(true)
GC.gc()
println("warmed_end_to_end_seconds=", @elapsed measure(false))
