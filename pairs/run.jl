# Use the previous stage's fixed CHT times and node centers. No fresh HC run.
const compact = get(ENV, "COMPACT","0") == "1"
if compact
    path=joinpath(@__DIR__,"..","light.jl")
    include_string(Main,replace(first(split(read(path,String),"testfile=")),",Test"=>""),path)
else
    import CertifiedHomotopyTracking as CH
    using Symbolics, Nemo, LinearAlgebra
end
if compact
    Base.include(CH, CH.src("posteriori/certificates/verify"))
end
using SHA
const C=AcbField(256)
const data=joinpath(@__DIR__,"data")
const out=get(ENV,"RESULT_DIR",joinpath(@__DIR__,"results"))
mkpath(out)
BLAS.set_num_threads(1)
@assert Threads.nthreads()==1

# Input with the same exact specialized coefficients, for a small local run.
# In particular the GL decimal rationals must not be cast with BigFloat.
function light_input(tag,n)
    S,vars=Nemo.polynomial_ring(C,["x$i" for i in 0:n];cached=false)
    raw=read(joinpath(data,tag*".jl"),String)
    expr=Meta.parse(first(split(first(split(last(split(raw,"\nF=")),"\nsys=")),"\ncp=")))
    function bind(x)
        x isa Expr || return x
        if x.head==:call && x.args[1]==:(//)
            return :(C(Nemo.QQ($x)))
        end
        Expr(x.head,map(bind,x.args)...)
    end
    args=vcat([Symbol("x$i") for i=0:n-1],[:t,:unit_i])
    f=Core.eval(Main,Expr(:->,Expr(:tuple,args...),bind(expr)))
    F=Base.invokelatest(f,vars...,C(0,1))
    terms=CH._TubeTerm{n}[]
    for (i,row) in enumerate(F)
        for (e,z) in zip(Nemo.exponent_vectors(row),Nemo.coefficients(row))
            @assert e[end] in (0,1)
            push!(terms,(i,e[end],Tuple(e[1:n]),z))
        end
    end
    cp=CH._chart_system(C,terms).compiled
    function h(x,t)
        first(x) isa AcbFieldElem && return cp.func_H(x,t)
        return [Nemo.evaluate(f,[x;t]) for f in F]
    end
    CH.fixture(C,n,h,cp.func_Jx,cp.func_dt;kind=:edge)
end

function sample(input,tag,i)
    stem="$tag-$i"
    dir=joinpath(data,stem)
    row=only(filter(s->startswith(s,"$tag\t$i\t"),readlines(joinpath(data,"baseline.tsv"))))
    a=split(row,'\t')
    @assert bytes2hex(sha256(read(joinpath(dir,"affine.wit"))))==last(a)
    wit=CH.load_certificate(input,joinpath(dir,"affine.wit"))
    old=[wit.first]
    for e in wit.tubes
        append!(old,e.inside)
        push!(old,e.right)
    end
    keep=parse.(Int,split(read(joinpath(dir,"keep.txt"),String)))
    @assert length(keep)==parse(Int,a[3])+1 && length(old)==length(keep)+parse(Int,a[12])
    @assert all(k->1-Rational{BigInt}(Float64(1-old[k].t))==old[k].t,keep)
    points=[(;t=Float64(1-old[k].t),x=ComplexF64.(old[k].x)) for k in keep]
    @assert count(k -> !all(C.(points[k].x) .== old[keep[k]].x),eachindex(keep))==parse(Int,a[13])
    start=Base.include(Main,joinpath(dir,"start.jl"))
    (;stem,start,tr=(;success=true,trace=points),old)
end

function check_boundaries(input,s,r)
    @assert r.success && r.affine_certified && length(r.links)==r.counts.accepted-1 && all(r.links)
    @assert all(e->e.affine_certified,r.tubes) && r.counts.accepted+r.counts.rejected==r.counts.trials
    @assert r.certified_hc_nodes==length(s.tr.trace)
    # Re-prove the old endpoint isolation and the new one with the plain checker.
    function link(old,node,j)
        sys=j==1 ? input.system : CH._chart_plan(input,j).node_system
        a=CH._replay_node(input.system, old;tangent=false)
        b=CH._replay_node(sys,node;tangent=false)
        @assert !isnothing(a) && !isnothing(b) && a.t==b.t
        return CH._transfers_root(a,1,b,j) || CH._transfers_root(b,j,a,1)
    end
    start=link(first(s.old),first(r.tubes).a,first(r.charts))
    finish=link(last(s.old),last(r.tubes).b,last(r.charts))
    println("LINK ",s.stem," ",start," ",finish," ",CH.solution(r))
    @assert start && finish
    start,finish
end
runpath(input,s)=CH.certify_projective_posteriori(input,s.start;trace=s.tr,
       projective_chart=:auto,require_affine=true,node_policy=:eager,max_depth=8)
function measure(base,s,reps,warm)
    input=base.input
    filename=joinpath(out,s.stem*".tsv")
    isfile(filename) && return
    if warm
        w=runpath(base,s)
        println("WARM ",s.stem," ",w.status," ",w.counts)
        flush(stdout)
    end
    signature=nothing
    open(filename*".part","w") do f
        println(f,"name\tround\tstatus\tB\tR\tW\tD\tdepth\tlinks\tswitches\tcharts\tstart\tfinish\tseconds\tbytes\tgc\tjit")
        for k in 1:reps
            GC.gc()
            z=@timed runpath(base,s)
            r=z.value
            c=r.counts
            println((s.stem,k,r.status,c,r.switches,z.time,z.compile_time))
            flush(stdout)
            same=r.success ? check_boundaries(input,s,r) : (false,false)
            sig=[(e.a.t,e.b.t,e.chart,e.r,e.ok) for e in r.attempts]
            @assert isnothing(signature) || signature==sig
            signature=sig
            println(f,join((s.stem,k,r.status,c.accepted,c.rejected,c.trials,c.splits,r.max_depth,
                  count(r.links),r.switches,join(r.charts,","),same...,z.time,z.bytes,z.gctime,z.compile_time),'\t'))
            flush(f)
        end
    end
    mv(filename*".part",filename)
end
function batch(tag,ids)
    todo=filter(i->!isfile(joinpath(out,"$tag-$i.tsv")),ids)
    isempty(todo) && return
    input=compact ? light_input(tag,tag=="gl24" ? 4 : 5) :
        CH.PolynomialInput(Base.include(Main,joinpath(data,tag*".jl")))
    prep=@timed CH.TubePlan(input)
    println("PLAN ",tag," ",prep.time," jit ",prep.compile_time)
    for (k,i) in enumerate(todo)
        s=sample(input,tag,i)
        println("BEGIN ",s.stem," ",length(s.tr.trace)," ",length(input.terms))
        flush(stdout)
        Base.invokelatest(measure,prep.value,s,parse(Int,get(ENV,"REPS","3")),k==1 && get(ENV,"WARM","1")=="1")
    end
end
for arg in ARGS
    tag,ids=split(arg,':')
    batch(tag,parse.(Int,split(ids,',')))
end
