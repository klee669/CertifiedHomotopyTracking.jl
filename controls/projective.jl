import CertifiedHomotopyTracking as CH
using Symbolics, Nemo, LinearAlgebra
BLAS.set_num_threads(1)
@assert Threads.nthreads()==1
const C=AcbField(256)
const out="results"
const dest="cases"
mkpath(out)
const header="system root round status B R W D depth links switches nonaffine chart0 chart1 start finish finite nodes seconds bytes gc jit"

function stored(input,tag,i)
    stem=joinpath(dest,"$tag-$i")
    witness=CH.load_certificate(input,stem*".wit")
    old=[witness.first]
    for e in witness.tubes
        append!(old,e.inside)
        push!(old,e.right)
    end
    grid=parse.(Int,split(read(stem*".idx",String)))
    points=[(;t=Float64(1-old[k].t),x=ComplexF64.(old[k].x)) for k in grid]
    @assert input.system.source.kind===:edge
    @assert all(k->1-Rational{BigInt}(points[k].t)==old[grid[k]].t &&
                 all(C.(points[k].x) .== old[grid[k]].x),eachindex(grid))
    return (;success=true, trace=points), first(old), last(old)
end

function same(input, old, node, j)
    system=j==1 ? input.system : CH._chart_plan(input,j).node_system
    a=CH._replay_node(input.system,old;tangent=false)
    b=CH._replay_node(system,node;tangent=false)
    @assert !isnothing(a) && !isnothing(b) && a.t==b.t
    return CH._transfers_root(a,1,b,j) || CH._transfers_root(b,j,a,1)
end

function certify(plan,x,tr)
    CH.certify_posteriori(plan,x;trace=tr,certification_chart=:projective,
                           max_depth=8,node_policy=:eager)
end

function runroot(plan,x,tag,i,rounds,warm)
    tr,a,b=stored(plan.input,tag,i)
    if warm
        w=@timed certify(plan,x,tr)
        println("WARM ",tag," ",w.time," ",w.compile_time," ",w.value.status)
        flush(stdout)
    end
    signature=nothing
    stem=joinpath(out,"$tag-$i")
    open(stem*".part","w") do f
        println(f,replace(header," "=>"\t"))
        for k=1:rounds
            GC.gc()
            z=@timed certify(plan,x,tr)
            r=z.value
            @assert r.method===:rouche_projective
            st=en=false
            if r.success
                @assert r.affine_certified && all(e->e.affine_certified,r.tubes)
                @assert all(r.links) && length(r.links)==length(r.tubes)-1
                @assert r.certified_hc_nodes==length(tr.trace)
                st=same(plan.input,a,first(r.tubes).a,first(r.charts))
                en=same(plan.input,b,last(r.tubes).b,last(r.charts))
            end
            c=r.counts
            @assert c.trials==c.accepted+c.rejected
            sig=(r.status,[(e.chart,e.a.t,e.b.t,e.ok,e.r) for e in r.attempts],st,en)
            @assert isnothing(signature) || signature==sig
            signature=sig
            row=(tag,i,k,r.status,c.accepted,c.rejected,c.trials,c.splits,r.max_depth,
                count(r.links),r.switches,count(!=(1),r.charts),
                isempty(r.charts) ? 0 : first(r.charts),isempty(r.charts) ? 0 : last(r.charts),
                st,en,r.affine_certified,r.certified_hc_nodes,z.time,z.bytes,z.gctime,z.compile_time)
            println(f,join(row,'\t'))
            flush(f)
        end
    end
    mv(stem*".part",stem*".tsv")
end

function batch(tag)
    ids=parse.(Int,split(read(joinpath(dest,tag*".ids"),String)))
    dir=joinpath("stage8","snapshot","inputs",tag)
    roots=readlines(joinpath(dir,"roots.txt"))
    sys=Base.include(Main,abspath(joinpath(dir,"system.jl")))
    plan=CH.TubePlan(CH.PolynomialInput(sys))
    for (n,i) in enumerate(ids)
        x=Base.include_string(Main,roots[i])
        try
            Base.invokelatest(runroot,plan,x,tag,i,length(ids)>1 ? 2 : 3,n==1)
        catch err
            err isa InterruptException && rethrow()
            open(joinpath(out,"$tag-$i.error"),"w") do io
                showerror(io,err,catch_backtrace())
            end
            println("ERROR ",tag," ",i," ",sprint(showerror,err))
            n==1 && rethrow()
        end
        if n==1 || n%25==0 || n==length(ids)
            println("DONE ",tag," ",n,"/",length(ids))
            flush(stdout)
        end
    end
end
for tag in ARGS
    batch(tag)
end
