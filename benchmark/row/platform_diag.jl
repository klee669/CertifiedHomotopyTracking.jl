include("tail4_row_path.jl")
using Random

# Trace only the generated tube Jacobian. This surface's x-Jacobian has
# integer constants and no moving parameters; scalar outputs stay scalar.
struct Tape
    id::Int
end
const code=String[]
name(t::Tape)="v"*string(t.id)
name(i::Integer)=repr(i)
function emit(op,a...)
    push!(code,string(op,"(",join(name.(a),","),")")); Tape(length(code))
end
for op in (:+,:-,:*,:^)
    @eval begin
        Base.$op(a::Tape,b::Tape)=emit($(QuoteNode(op)),a,b)
        Base.$op(a::Tape,b::Integer)=emit($(QuoteNode(op)),a,b)
        Base.$op(a::Integer,b::Tape)=emit($(QuoteNode(op)),a,b)
    end
end
Base.:-(a::Tape)=emit(:-,a)
function freeze(sys,jac,file)
    empty!(code);append!(code,["x[1]","x[2]","x[3]","x[4]","t"])
    mat=jac(sys,Tape.(1:4),Tape(5))
    open(file,"w") do io
        println(io,"function (s,x,t)")
        for (i,expr) in pairs(code);println(io,"v",i,"=",expr);end
        println(io,"reshape(Any[",join(vec(name.(mat)),","),"],4,4)\nend")
    end
end
function diag(out,other)
    sys=Reuse.arb_surface(53); jac=tube_jacobian(sys)
    file=joinpath(out,"tube.jl");freeze(sys,jac,file)
    own=Base.include(Main,file)
    alt=isnothing(other) ? own : Base.include(Main,other)
    run_diag(sys,jac,own,alt,out,isnothing(other)) |> identity
end
function run_diag(sys,jac,own,alt,out,mac)
    # Keep generated-function creation outside the new world-age boundary.
    Base.invokelatest(replay_diag,sys,jac,own,alt,out,mac)
end
function replay_diag(sys,jac,own,alt,out,mac)
    start=sys.CC.([1,0,1,.25])
    for (label,f) in (("native",jac),("own",own),("swap",alt))
        mac && label=="swap" && continue
        ev=evaluator(Reuse,Val(:plain),nothing,f,row_defect)
        open(joinpath(out,label*".csv"),"w") do io
            obs=(s,t,x,v,prev,hprev,A,r,B,p,d,a)->println(io,join((Float64(t),a.step,r,a.k),","))
            res=Reuse.arb_direct(sys,start;max_bits=85,evaluator=ev,observe=obs)
            println((;label,res.status,res.accepted,res.raises));flush(stdout)
            @assert res.status===:success && res.t==1
        end
    end
    @assert read(joinpath(out,"native.csv"))==read(joinpath(out,"own.csv"))
end
function targets(out)
    open(out,"w") do io
        for seed=1:4
            rng=MersenneTwister(seed)
            zs=[cis(2pi*rand(rng)) for _=1:3]
            vals=[Rational{BigInt}(u) for z in zs for u in (real(z),imag(z))]
            println(io,join([string(seed);[string(numerator(q),"/",denominator(q)) for q in vals]],","))
        end
    end
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    BLAS.set_num_threads(1)
    targets(joinpath(first(ARGS),"targets.csv"))
    diag(first(ARGS),length(ARGS)==2 ? ARGS[2] : nothing)
end
