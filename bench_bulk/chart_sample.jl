include("run.jl")
const ids=parse.(Int,ARGS[3:end])
@assert ids==[1,3,47,1014]
const atlas=setup("jl-on")

function check_charts()
    @assert DEG==4 && n36==5
    z=[C(k+2,1-k) for k=1:n36]
    t=C(3//8)
    f=CH.evaluate_H(sys,z,t)
    j=CH.evaluate_Jac(sys,z,t)
    dt=CH.evaluate_dt(sys,z,t)
    for k=1:n36
        y=rechart(z,1,k+1,C)
        s=y[1]
        jf=hcat(DEG*f-j*z,j[:,setdiff(1:n36,[k])])
        @assert all(Nemo.overlaps.(compiled_f[k+1](y,t),s^DEG .* f))
        @assert all(Nemo.overlaps.(compiled_j[k+1](y,t),s^(DEG-1) .* jf))
        @assert all(Nemo.overlaps.(compiled_dt[k+1](y,t),s^DEG .* dt))
    end
    println("checked F, J and dt in five charts")
    @assert isnothing(rechart([C(0),C(1)],1,2,C))
end

# Replay the original post-refinement guards. Every path selected here
# had zero recorded switches; fail loudly if it would have switched.
function legacy(x,events)
    s=atlas[1]
    function refine(s,x,t,r,endpoint,unit)
        node=Reuse.arb_refine(s,x,t,r,endpoint,unit)
        isnothing(node) && return nothing
        a=CH.norm_inf(node.x)
        a<=2 && return node
        cc=s.CC; j=argmax(CH._box_norm.(node.x))
        target=CH.system_with_precision(atlas[j+1],precision(cc))
        cover=node.x .+ unit*cc(node.r)
        rad=node.r
        cause=:limit;delta=NaN;r2=NaN
        for _=1:50
            small=Reuse.arb_refine(s,node.x,t,rad,nothing,unit)
            if isnothing(small);cause=:old_refine;break;end
            delta=CH.norm_inf(small.x-node.x);r2=small.r
            oldbox=small.x .+ unit*cc(r2)
            if !all(contains.(cover,oldbox));cause=:old_containment;break;end
            image=rechart(oldbox,1,j+1,cc)
            if !isnothing(image)
                mid=CH.get_mid.(rechart(small.x,1,j+1,cc))
                proposal=max(2.0^-45,1.1*CH.norm_inf(image-mid))
                for _=1:3
                    q=Reuse.arb_refine(target,mid,t,proposal,nothing,unit)
                    if !isnothing(q) && all(contains.(q.x .+ unit*cc(q.r),image))
                        error("unexpected switch in the archived zero-switch control")
                    end
                    proposal*=2
                end
            end
            rad=r2/2
        end
        push!(events,(;t=Float64(t),new=j,mag=a,r=node.r,r2,delta,cause))
        node
    end
    ev=evaluator(Reuse,Val(:plain),nothing,(s,y,t)->CH.evaluate_Jac(s,y,t),row_defect)
    v=Reuse.arb_direct(s,x;max_bits=512,evaluator=ev,refiner=refine)
    @assert v.status===:success && v.t==1
    (;steps=v.accepted,box=v.rootbox,chart=1,endpoint=v.endpoint)
end

# Tighten inside the last certified fiber before dividing by a potentially
# small chart coordinate. This is a post-run audit, not part of tracking.
function tight_endpoint(v)
    s=CH.system_with_precision(atlas[v.chart],precision(C))
    face,rad,_=v.endpoint
    face=C.(face); t=C(1)
    x=CH.get_mid.(face)
    for _=1:8
        A=CH.get_mid.(CH.compute_preconditioner(s,x,t))
        x=CH.get_mid.(x-A*CH.evaluate_H(s,x,t))
    end
    A=CH.get_mid.(CH.compute_preconditioner(s,x,t))
    small=2.0^-100
    ok,k=CH.krawczyk_test(s,x,t,small,A,CH.evaluate_H(s,x,t);rho=0.25)
    distance=CH.norm_inf(x-face)
    linked=R(distance)+R(small)<R(rad)
    unit=C(R("0 +/- 1"),R("0 +/- 1"))
    box=rechart(x .+ unit*C(small),v.chart,1,C)
    println("LINK chart=",v.chart-1," k=",k," shift=",distance," radius=",rad," linked=",linked)
    @assert ok && linked && !isnothing(box)
    box
end

# A shared Krawczyk uniqueness box, not an overlap/decimal comparison.
function same_root(u,v)
    a=C.(u);b=C.(v);t=C(1)
    x=CH.get_mid.(a)
    for _=1:5
        A=CH.get_mid.(CH.compute_preconditioner(sys,x,t))
        x=CH.get_mid.(x-A*CH.evaluate_H(sys,x,t))
    end
    radius=1.01*max(CH.norm_inf(a-x),CH.norm_inf(b-x),2.0^-120)
    A=CH.get_mid.(CH.compute_preconditioner(sys,x,t))
    ok,k=CH.krawczyk_test(sys,x,t,radius,A,CH.evaluate_H(sys,x,t);rho=0.99)
    (;ok,k,radius)
end

function sample()
    check_charts()
    passed=Int[]
    for i in ids
        x=atlas[1].CC.(starts[i]);events=NamedTuple[]
        old=legacy(x,events)
        println("OLD ",i," steps=",old.steps," hits=",length(events)," containment=",
            count(e->e.cause==:old_containment,events)," first=",isempty(events) ? nothing : first(events))
        open(joinpath(dir,"legacy-$i.tsv"),"w") do f
            println(f,"t\tnew\tmag\tr\tr2\tdelta\tcause")
            for e in events;println(f,join(values(e),'\t'));end
        end
        empty!(events)
        w=direct_path(atlas,x,true;on_event=e->push!(events,e))
        println("NEW ",i," ok=",w.ok," status=",w.status," steps=",w.steps,
                " attempts=",length(events)," switches=",w.switches)
        for e in events[1:min(5,end)];println("EVENT ",i," ",e);end
        flush(stdout)
        @assert w.ok
        try
            a=same_root(tight_endpoint(old),tight_endpoint(w))
            println("UNIQUE ",i," ",a);flush(stdout)
            a.ok && push!(passed,i)
        catch e
            showerror(stderr,e,catch_backtrace());println(stderr)
        end
        @assert i==1 ? w.switches==0 : w.switches>0
        # Exercise the production call after compiling the chosen charts.
        GC.gc()
        tm=@timed direct_path(atlas,x,true)
        @assert tm.value.ok && tm.value.steps==w.steps && tm.value.switches==w.switches
        @assert all(isequal.(tm.value.box,w.box))
        println("WARM ",i," ",tm.time," ",tm.bytes);flush(stdout)
    end
    @assert passed==ids
end
sample()
