include("sample.jl")

# Instrument a private copy of the exact verifier. Exclusive counters:
# subtract each child's inclusive time and bytes from its caller.
module Measured
using Nemo, LinearAlgebra
using CertifiedHomotopyTracking: PolynomialInput, evaluate_H, evaluate_Jac, evaluate_dt,
    get_mid_vec, get_mid, load_certificate, _PathWitness, _coefficient_value, _endpoint_enclosure_x,
    _jac_storage, _replay_jacobian, _replay_H, _replay_dt
const calls = Dict{String,Int}()
const elapsed = Dict{String,Int}()
const allocated = Dict{String,Int}()
const loc = Ref("root")
const bytesbuf = Ref{Int64}(0)
bytes() = (Base.gc_bytes(bytesbuf); bytesbuf[])
function tick(name)
    parent = loc[]
    loc[] = name
    calls[name] = get(calls,name,0)+1
    return parent, bytes(), time_ns()
end
function tock(s)
    dt = Int(time_ns()-s[3])
    db = bytes()-s[2]
    name, parent = loc[], s[1]
    loc[] = parent
    elapsed[name] = get(elapsed,name,0)+dt
    allocated[name] = get(allocated,name,0)+db
    elapsed[parent] = get(elapsed,parent,0)-dt
    allocated[parent] = get(allocated,parent,0)-db
end
const stages = Set([:load_certificate,:_replay_node,:_replay_curve,:_replay_equations,
    :_replay_inverse,:_replay_contains,:_replay_columns,:_translate_axis,:_replay_selective,
    :_replay_score,:_replay_bound,:evaluate_H,:evaluate_dt,:evaluate_Jac,:_replay_jacobian,
    :_replay_H,:_replay_dt])
function instrument(ex)
    ex isa Expr || return ex
    ex.head in (:quote,:inert) && return ex
    if ex.head === :function
        ex.args[2] = instrument(ex.args[2])
        return ex
    end
    if ex.head == :(=)
        ex.args[2] = instrument(ex.args[2])
        return ex
    end
    for i in eachindex(ex.args)
        ex.args[i] = instrument(ex.args[i])
    end
    if ex.head === :call && ex.args[1] in stages
        name = string(ex.args[1])
        label = ex.args[1] in (:evaluate_Jac,:evaluate_H,:_replay_inverse,:_replay_jacobian) ?
            :(loc[] * "/" * $name) : name
        return :(let m = tick($label)
            val = $ex
            tock(m)
            val
        end)
    end
    return ex
end
Base.include(instrument, @__MODULE__, joinpath(@__DIR__,"../src/certificates/verify.jl"))
end

function profile_one(io,input,id)
    file = filename(id)
    x = startpoint(id)
    old = @timed CH.verify_certificate(input,x,file)
    for d in (Measured.calls,Measured.elapsed,Measured.allocated)
        empty!(d)
    end
    m = @timed Measured.verify_certificate(input,x,file)
    @assert old.value.success && isequal(old.value,m.value)
    println("PATH ",id," B=",m.value.tubes," old=",old.bytes," profile=",m.bytes,
            " seconds=",old.time," jit=",old.compile_time)
    for k in sort(collect(keys(Measured.calls)))
        println(io,join((id,k,Measured.calls[k],Measured.allocated[k],Measured.elapsed[k]),'\t'))
    end
    println(io,join((id,"total",1,old.bytes,round(Int,old.time*1e9)),'\t'))
    flush(io)
end
function profile_all(input)
    open("out/profile.tsv","w") do io
        println(io,"id\tstage\tcalls\tbytes\tns")
        profile_one(devnull,input,14)
        profile_one(devnull,input,245)
        for i in ids
            profile_one(io,input,i)
        end
    end
end
setup(profile_all)
