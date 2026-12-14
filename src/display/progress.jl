# One writer per solve. No background timer: redraw at solver events only.
mutable struct _Screen{S}
    io::IO
    state::S
    lock::ReentrantLock
    start::UInt64
    next::UInt64
    lines::Int
end

function _Screen(io, state)
    now = time_ns()
    return _Screen(io, state, ReentrantLock(), now, now + 300_000_000, 0)
end

function _with_display(f, enabled, make, args...)
    io = stdout
    if !enabled || !(io isa Base.TTY) || get(ENV,"TERM","") == "dumb" ||
       get(ENV,"CI","") in ("1","true")
        return f(nothing)
    end
    return _run_display(f, _Screen(io, make(args...)))
end

function _run_display(f, screen)
    try
        result = f(screen)
        _refresh!(screen, result.status)
        return result
    finally
        screen.lines > 0 && println(screen.io)
    end
end

# Leave the cursor at the last line. Only erase lines owned by this frame.
function _refresh!(screen, status=nothing)
    now = time_ns()
    final = !isnothing(status)
    !final && now < screen.next && return
    final && screen.lines == 0 && now-screen.start < 300_000_000 && return
    io = screen.io
    rows, cols = displaysize(io)
    width = max(1, cols-1)
    color = get(io, :color, true) && !haskey(ENV, "NO_COLOR")
    elapsed = string(round((now-screen.start)/1e9; digits=1), "s")
    lines = _frame(screen.state, width, max(1,rows-1), color, elapsed, status)
    out = IOBuffer()
    old = min(screen.lines,max(1,rows-1))
    old > 1 && print(out, "\e[",old-1,"A")
    for i in 1:max(old,length(lines))
        i > 1 && print(out, '\n')
        print(out, "\r\e[2K")
        i <= length(lines) && print(out, lines[i])
    end
    old > length(lines) && print(out,"\e[",old-length(lines),"A")
    write(io, take!(out))
    flush(io)
    screen.lines = length(lines)
    screen.next = time_ns() + 150_000_000
    return nothing
end

_ink(color, code, s) = color ? string("\e[",code,"m",s,"\e[0m") : s
_dim(color, s) = _ink(color,90,s)
_teal(color, s) = _ink(color,36,s)
_failed(status) = !isnothing(status) && status !== :success
_units(n, noun) = string(n, " ", noun, n == 1 ? "" : "s")
_percent(x, status) = string(status !== :success ?
    min(99.9, floor(1000x)/10) : 100.0, "%")

function _bar(color, fraction, width)
    n = clamp(floor(Int,width*fraction),0,width)
    head = 0 < n < width ? "╸" : ""
    return _teal(color, "━"^(n-length(head))*head) * _dim(color, "─"^(width-n))
end

# All strings passed to _fit are unstyled. Never wrap into the REPL prompt.
function _fit(text, width)
    textwidth(text) <= width && return text
    n = 0
    for (i,c) in pairs(text)
        n += textwidth(c)
        n >= width && return text[1:prevind(text,i)]*"…"
    end
    return text
end

function _path_frame(draw, label, fraction, detail, width, rows, color, elapsed, status)
    percent = _percent(fraction,status)
    suffix = _failed(status) ? string(percent,"  ",status) : percent
    title = label*"  "
    tail = "  "*suffix*"  "*elapsed
    room = width - textwidth(title) - textwidth(tail)
    if room < 6
        compact = _failed(status) ? string(status,"  ",percent) : suffix*"  "*label
        return [_fit(compact,width)]
    end
    line = title*draw(room)*(_failed(status) ? _ink(color,31,tail) : tail)
    return rows < 2 ? [line] : [line, _dim(color,_fit("  "*detail,width))]
end

mutable struct _DirectDisplay
    fraction::Float64
    steps::Int
    bits::Int
end

function _advance_display!(screen, tick, goal, steps, bits)
    isnothing(screen) && return
    s = screen.state
    s.fraction, s.steps, s.bits = tick/goal, steps, bits
    _refresh!(screen)
end

function _frame(s::_DirectDisplay, width, rows, color, elapsed, status)
    detail = _units(s.steps,"step")*" · $(s.bits) bits"
    _path_frame("Tracking", s.fraction, detail, width, rows, color, elapsed, status) do room
        _bar(color,s.fraction,min(room,32))
    end
end
