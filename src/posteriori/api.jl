export certify_posteriori, prepare_certifier, collect_hc_trace

"""Prepare a reusable Rouché verifier for one fixed homotopy."""
prepare_certifier(input::PolynomialInput; kwargs...) = TubePlan(input; kwargs...)
function prepare_certifier(input::_GeneralCircuitInput)
    P, v = Nemo.polynomial_ring(input.system.CC, "v"; cached=false)
    return _CircuitPlan(input, input.system, P, v)
end
prepare_certifier(cp::CompiledHomotopy; precision=256, kwargs...) =
    prepare_certifier(CircuitInput(cp; precision); kwargs...)
prepare_certifier(sys::SpecializedHomotopy; kwargs...) = prepare_certifier(CircuitInput(sys); kwargs...)

certify_posteriori(cp::CompiledHomotopy, start; precision=256, kwargs...) =
    certify_posteriori(prepare_certifier(cp; precision), start; kwargs...)
certify_posteriori(sys::SpecializedHomotopy, start; kwargs...) =
    certify_posteriori(prepare_certifier(sys), start; kwargs...)

function collect_hc_trace(plan::_AbstractTubePlan, start)
    x = _convert_fixed_const_values(plan.input.system.CC, start)
    return plan isa _CircuitPlan ? _circuit_hc_trace(plan, x) : _tube_hc_trace(plan, x)
end
collect_hc_trace(H::Union{CompiledHomotopy,SpecializedHomotopy,CircuitInput}, start) =
    collect_hc_trace(prepare_certifier(H), start)
