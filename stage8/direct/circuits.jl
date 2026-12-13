# Load only in a rational driver, after tail4_row_path.jl and projective.jl.
Base.include(Reuse, joinpath(@__DIR__, "..", "..", "benchmark", "row", "rational.jl"))

function _circuit_jacobian(sys, x, t)
    # A symbolic derivative can cancel a pole. Demand an enclosure of every
    # original division gate on the same enlarged tube as the Jacobian.
    CH.evaluate_H(sys, x, t)
    return CH.evaluate_Jac(sys, x, t)
end

direct_path(input::CH.PolynomialInput, x; stop=1.0) =
    direct_path([input.system], x, false; stop)

function direct_path(input::CH._GeneralCircuitInput, x; stop=1.0)
    sys = input.system
    exact = all(iszero, CH.evaluate_H(sys, x, sys.CC(0)))
    kernel = evaluator(Reuse, Val(:plain), nothing, _circuit_jacobian, row_defect)
    v = Reuse.arb_direct(sys, x; stop, max_bits=512,
        evaluator=Reuse.reject_unresolved(kernel), certified_start=!exact)
    ok = v.status === :success && v.t == stop
    return (; ok, steps=v.accepted, box=ok ? copy(v.rootbox) : nothing,
        switches=0, status=v.status, chart=1, endpoint=v.endpoint, t=v.t,
        bits=v.bits_used, builds=v.builds)
end
