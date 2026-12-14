# One slot per *original* HC interval. A positive ID groups the intervals
# of one accepted tube; a negative ID is a proposal, not a proof.
mutable struct _TraceDisplay
    fraction::Float64
    times::Vector{Rational{BigInt}}
    slots::Vector{Int}
    tubes::Int
    proposals::Int
    blocks::Int
    last_rejection::UnitRange{Int}
end
_TraceDisplay() = _TraceDisplay(0.0, Rational{BigInt}[], Int[], 0, 0, 1, 1:0)

function _hc_display!(screen, t, start, goal)
    isnothing(screen) && return
    screen.state.fraction = start == goal ? 0.0 : clamp(abs((t-start)/(goal-start)),0,1)
    _refresh!(screen)
end

function _trace_display!(screen, times)
    isnothing(screen) && return
    s = screen.state
    s.times = times
    s.slots = zeros(Int,length(times)-1)
    s.tubes = s.proposals = 0
    s.blocks = 1
    s.last_rejection = 1:0
    _refresh!(screen)
end

function _tube_display!(screen, a, b, ok=nothing)
    isnothing(screen) && return
    s = screen.state
    lo = searchsortedlast(s.times,a.t)
    hi = searchsortedfirst(s.times,b.t)-1
    lock(screen.lock) do
        if isnothing(ok)
            s.proposals += 1
            s.last_rejection = 1:0
            s.slots[lo:hi] .= -s.proposals
        elseif ok
            s.tubes += 1
            # _bridge! visits both children in order. Count a split interval
            # as covered only when its rightmost descendant has succeeded.
            b.t == s.times[hi+1] && (s.slots[lo:hi] .= s.tubes)
        else
            s.slots[lo:hi] .= 0
            s.last_rejection = lo:hi
        end
        _refresh!(screen)
    end
end

function _retry_display!(screen, times, parts)
    isnothing(screen) && return
    s = screen.state
    lo = searchsortedfirst(s.times,first(times))
    s.slots[lo:lo+length(times)-2] .= 0
    s.tubes -= sum(count(a->a.ok, p.attempts) for p in parts)
    s.blocks = 1
    s.last_rejection = 1:0
end

function _trace_bar(slots, width, color, failed=1:0)
    n = length(slots)
    out = IOBuffer()
    if 3n <= width
        # At full resolution remove the internal dividers of a merged run.
        unit = min(6,width÷n)
        i = 1
        while i <= n
            id = slots[i]
            j = i
            while id != 0 && j < n && slots[j+1] == id
                j += 1
            end
            fill = i in failed ? "×" : id > 0 ? "█" : id < 0 ? "·" : " "
            text = "["*fill^((j-i+1)*unit-2)*"]"
            print(out,_ink(color,i in failed ? 31 : id > 0 ? 36 : id < 0 ? 33 : 90,text))
            i = j+1
        end
    else
        # A pixel can cover several intervals: never paint a mixed bin solid.
        bins = min(width-2, n)
        print(out,_dim(color,"["))
        for k in 1:bins
            i, j = (k-1)*n÷bins+1, k*n÷bins
            group = @view slots[i:j]
            if !isempty(failed) && first(failed) <= j && i <= last(failed)
                print(out,_ink(color,31,"×"))
            elseif all(>(0),group)
                divider = i > 1 && slots[i-1] > 0 && slots[i-1] != slots[i]
                print(out,_teal(color,divider && i < n && slots[i+1] == slots[i] ? "│" : "█"))
            elseif any(<(0),group)
                print(out,_ink(color,33,"▒"))
            else
                print(out,_dim(color,any(>(0),group) ? "░" : "·"))
            end
        end
        print(out,_dim(color,"]"))
    end
    return String(take!(out))
end

function _frame(s::_TraceDisplay, width, rows, color, elapsed, status)
    if isempty(s.slots)
        return _path_frame("Numerical trace",s.fraction,"HomotopyContinuation.jl",width,rows,color,elapsed,status) do room
            _bar(color,s.fraction,min(room,32))
        end
    end
    n = length(s.slots)
    detail = _units(s.tubes,"tube")*" · "*_units(n,"HC interval")
    s.blocks > 1 && (detail *= " · $(s.blocks) blocks")
    fraction = count(>(0),s.slots)/n
    _path_frame("Certification",fraction,detail,width,rows,color,elapsed,status) do room
        failed = status in (:max_depth,:midpoint_failed) ? s.last_rejection : (1:0)
        _trace_bar(s.slots,min(room,48),color,failed)
    end
end
