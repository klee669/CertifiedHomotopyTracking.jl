export certified_paths, verify_certificates

"""
    certified_paths(input_or_plan, starts; kwargs...)

Iterate over a posteriori path results in start order. Prepare the certifier
once; compute a path only when requested. Options are forwarded to
`certify_posteriori`. Failed paths are yielded too. Use `enumerate` for
indices and save or consume each result before requesting the next.
Collecting results retains their traces and candidate histories.
"""
function certified_paths(plan::_AbstractTubePlan, starts; kwargs...)
    return (certify_posteriori(plan, x; kwargs...) for x in starts)
end
certified_paths(input::Union{CircuitInput,CompiledHomotopy,SpecializedHomotopy}, starts; kwargs...) =
    certified_paths(prepare_certifier(input), starts; kwargs...)

"""
    verify_certificates(input::PolynomialInput, jobs; streaming=true)

Lazily replay an iterable of `(start, source)` pairs, one file or stream per
start. Filenames are opened and closed within each iteration. No numerical
tracking or search is performed. Results, including failures, are yielded
in input order. Consume the entire iterator to check all supplied paths.
This does not establish completeness or distinctness of the supplied starts.
"""
function verify_certificates(input::PolynomialInput, jobs; streaming::Bool=true)
    return (verify_certificate(input, start, source; streaming) for (start, source) in jobs)
end
