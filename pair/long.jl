include("rational.jl")

# Exact start ones(n). Each equation is strictly increasing on the positive
# axis at the selected root. Lower-triangular coupling throughout.
const cases = [
    (:dip,1,5), (:dip,1,10), (:dip,1,16), (:dip,2,10),
    (:twice,3,7), (:twice,5,5),
    (:affine,1,7), (:affine,2,12),
    (:ramp,1,24), (:ramp,1,48), (:ramp,3,40), (:ramp,4,48), (:ramp,5,48)
]

function example(kind,n,k)
    @variables t
    x = [Symbolics.variable(Symbol("z", i)) for i=1:n]
    if kind == :ramp
        # Distance to x_i=0 is >= 1. Rapid change near the right end.
        f = Num[x[1]-1-(((1+t)^k-1)*(1//(1<<k)))/x[1]]
        for i in 2:n
            push!(f, x[i]-1-(x[i-1]-1)/x[i]^i)
        end
    else
        if kind == :affine
            # From x=1 to 2^-k with a zero of the numerator-free pole
            # x=0 never reached. Parameter enters affinely.
            f = Num[x[1]-1/x[1]+((1<<k)-(1//(1<<k)))*t]
        else
            u = kind == :dip ? 1-2t : 2*(1-2t)^2-1
            delta = 1//(1<<(2k))
            s = delta+(1-delta)*u^2
            f = Num[x[1]-s/x[1]]
        end
        for i in 2:n
            push!(f,x[i]-x[i-1]/x[i])
        end
    end
    return compile_homotopy(f,x,t)
end

# Control: the eager circuit path, with j restricted to i+1. Use the same
# routines for every node, tube, failed-pair bridge, link and final enclosure.
function adjacent(input, start, trace)
    C=input.system.CC
    P,v=Nemo.polynomial_ring(C,"v";cached=false)
    plan=CH._CircuitPlan(input,input.system,P,v)
    x=[CH._coefficient_value(C,z) for z in start]
    history=CH._TubeHistory()
    mesh=CH._tube_mesh(plan,trace)
    nodes=mesh.nodes
    status=:success
    if !CH._certify_all_nodes!(plan,mesh)
        status=:node_refinement_failed
    elseif first(mesh.times)!=0 || last(mesh.times)!=1
        status=:incomplete_trace
    elseif !all(abs.(nodes[1].x-x) .< input.system.RR(nodes[1].radius))
        status=:start_mismatch
    else
        for i in 1:length(nodes)-1
            a,b=nodes[i],nodes[i+1]
            e=CH._attempt_tube!(history,plan,a,b,view(nodes,i+1:i))
            e.ok && continue
            status=CH._bridge!(history,plan,e,0,8)
            status==:success || break
        end
    end
    q=CH._tube_path_result(plan,trace,nodes,history,status,:eager)
    return CH.PosterioriPathResult(merge(q.data,(;method=:rouche_circuit)))
end

function save_trace(tag,tr)
    open(joinpath(outdir,tag*".tsv"),"w") do io
        for p in tr.trace
            println(io,join([p.t;real.(p.x);imag.(p.x)],'\t'))
        end
    end
end

function trial(inputs,k,tag)
    a,b=inputs
    n=b.system.compiled.n_vars
    x=cc256.(ones(Int,n))
    y=a.system.CC.(ones(Int,n))
    GC.gc(true)
    h=@timed CH._circuit_hc_trace((;input=b),x)
    tr=h.value
    N=length(tr.trace)-1
    if k==0
        save_trace(tag,tr)
        println((;tag,N,tr.status,tr.accepted_steps,tr.rejected_steps));flush(stdout)
    end
    @assert tr.success && N>0
    timed=Dict{Symbol,Any}()
    order=(:merged,:adjacent,:direct53,:direct256)
    for m in (iseven(k) ? order : reverse(order))
        GC.gc(true)
        if m===:merged
            timed[m]=@timed certify_posteriori(b,x;trace=tr,node_policy=:eager,max_depth=8)
        elseif m===:adjacent
            timed[m]=@timed adjacent(b,x,tr)
        elseif m===:direct53
            timed[m]=@timed direct_path(a,y)
        else
            timed[m]=@timed direct_path(b,x)
        end
    end
    p=timed[:merged].value
    q=timed[:adjacent].value
    same=p.success && q.success && all(isequal.(CH.certified_region(p),CH.certified_region(q)))
    for m in order
        g=timed[m]; r=g.value
        post=m in (:merged,:adjacent)
        if post
            c=r.counts
            B,W,R,S,I=c.accepted,c.trials,c.rejected,c.splits,c.interior
            bits,depth,links=256,r.max_depth,length(r.links)
            maxspan=maximum((1+length(e.inside) for e in r.tubes);init=0)
            linked=r.success && all(r.links) && links==B-1
            if r.success
                @assert linked && B==N-I+S && r.certified_hc_nodes==N+1
                @assert m!==:adjacent || I==0
            end
            ok,match=r.success,same
        else
            B,W,R,S,I=r.steps,r.builds,-1,0,0
            bits,depth,links,maxspan=r.bits,0,-1,0
            ok=r.ok
            match=same_root(b.system,p.success ? p : q,r)
        end
        hc=post ? h.time : 0.0
        jit=g.compile_time+(post ? h.compile_time : 0.0)
        bytes=g.bytes+(post ? h.bytes : 0)
        store((;tag,n,k,method=m,ok,status=r.status,match,N,hc_rejected=tr.rejected_steps,
                B,W,R,S,I,depth,maxspan,links,bits,hc,cert=g.time,total=hc+g.time,
                bytes,certbytes=g.bytes,jit,gc=g.gctime+(post ? h.gctime : 0.0)))
        println((;tag,k,m,ok,match,N,B,W,R,S,I,cert=g.time,jit));flush(stdout)
    end
    return tr.trace
end

function bench(kind,n,k)
    tag=join((kind,n,k),"_")
    println("START ",tag);flush(stdout)
    cp=example(kind,n,k)
    inputs=CircuitInput(cp,AcbField(53)),CircuitInput(cp,cc256)
    @assert all(input->!(input isa PolynomialInput),inputs)
    trace=trial(inputs,0,tag)
    for round in 1:4
        @assert isequal(trial(inputs,round,tag),trace)
    end
end

for spec in cases
    try
        Base.invokelatest(bench,spec...)
    catch err
        showerror(stdout,err,catch_backtrace());println();flush(stdout)
        open(joinpath(outdir,"failure.txt"),"a") do io
            println(io,spec,": ",sprint(showerror,err))
        end
    end
end
