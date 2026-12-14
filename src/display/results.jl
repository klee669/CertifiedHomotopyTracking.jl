function _result_summary(io, result, fields)
    get(io,:compact,false) && return show(io,result)
    print(io,nameof(typeof(result)))
    width = maximum(p -> length(first(p)), fields) + 3
    for (key,value) in fields
        print(io,"\n  ",rpad(key*":",width),value)
    end
end

function Base.show(io::IO, ::MIME"text/plain", r::TrackResult)
    bits = r.initial_precision == r.final_precision ? string(r.final_precision) :
        "$(r.initial_precision) → $(r.final_precision)"
    _result_summary(io,r,("status"=>r.status,"steps"=>r.accepted_steps,"rejected"=>r.rejected_steps,
                          "precision"=>bits*" bits","final t"=>r.final_t))
end

function Base.show(io::IO, ::MIME"text/plain", r::PosterioriPathResult)
    haskey(r,:precision) || return show(io,r)
    method = r.method === :rouche_circuit ? "Rouché (circuit)" : "Rouché"
    _result_summary(io,r,("status"=>r.status,"method"=>method,"HC points"=>length(r.hc_trace.trace),
                          "tubes"=>r.total_boxes,"rejected"=>r.counts.rejected,"splits"=>r.counts.splits,
                          "chart"=>r.certification_chart,"precision"=>"$(r.precision) bits"))
end

function Base.show(io::IO, ::MIME"text/plain", r::MonodromyResult)
    done = sum(e -> length(e.correspondence12),r.edges;init=0)
    total = length(r.edges)*r.max_roots
    fibers = [length(v.solutions) for v in r.vertices]
    sizes = length(fibers) <= 8 ? string(fibers) : "[$(join(first(fibers,4), ", ")), …, $(last(fibers))]"
    _result_summary(io,r,("status"=>r.status,"vertices"=>length(r.vertices),"edges"=>length(r.edges),
                          "fiber sizes"=>sizes,"correspondences"=>"$done/$total",
                          "failed paths"=>r.diagnostics.total_failed_paths))
end
