mutable struct _GraphDisplay
    labels::Vector{String}
    counts::Vector{Int}
    target::Int
    active::Int
end

function _GraphDisplay(vertices,edges,n)
    ids = IdDict(v=>i for (i,v) in pairs(vertices))
    labels = [string(get(ids,e.node1,"?")," ↔ ",get(ids,e.node2,"?")) for e in edges]
    return _GraphDisplay(labels,[length(e.correspondence12) for e in edges],n,1)
end

function _edge_display!(screen, k, edge)
    isnothing(screen) && return
    s = screen.state
    s.active = k
    s.counts[k] = length(edge.correspondence12)
    _refresh!(screen)
end

function _frame(s::_GraphDisplay, width, rows, color, elapsed, status)
    total = length(s.counts)*s.target
    summary = "$(sum(s.counts))/$total"
    tag = _failed(status) ? "  "*string(status) : ""
    header = "Monodromy  $summary correspondences$tag  $elapsed"
    textwidth(header) > width && (header = _fit("Monodromy  $summary$tag  $elapsed", width))
    lines = [_failed(status) ? _ink(color,31,header) : header]
    rows == 1 && return lines
    visible = length(s.labels) <= min(8,rows-1) ? eachindex(s.labels) : (s.active:s.active)
    labelwidth = maximum(textwidth,s.labels)
    digits = ndigits(s.target)
    size = min(20,width-labelwidth-2digits-7)
    for k in visible
        count = s.counts[k]
        text = "  "*rpad(s.labels[k],labelwidth)*"  "
        counter = lpad(count,digits)*"/"*string(s.target)
        if size < 4
            push!(lines,_fit(text*counter,width))
        else
            bar = _bar(color,count/s.target,size)
            push!(lines,text*bar*"  "*counter)
        end
    end
    return lines
end
