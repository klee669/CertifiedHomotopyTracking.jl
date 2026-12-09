include("all_unified.jl")
function compare_worst(i)
    x=starts[i]; tr=trace_for(x);@assert tr.success
    pts=CH._prepare_trace_points(sys,tr.trace;time_map=CH._posteriori_default_time_map(sys.source))
    a,b=[node(Rational{BigInt}(p.t),p.x) for p in pts[1:2]]
    for opt in (false,true)
        factored[]=opt;certify_interval(a,b,(),TrialCounts(zeros(Int,6)))
    end
    chains=[];norms=[];ends=[]
    open("results/worst-$i.tsv","w") do io
        println(io,"rep\topt\tcert\tbytes\tshift\tupper\tsearch\ttubes\treject\tcalls\tsplit\tmaxk")
        profileU[]=true
        for (rep,opt) in enumerate((false,true,true,false))
            factored[]=opt;empty!(event);fill!(counters,0);searching[]=0
            c=TrialCounts(zeros(Int,6));GC.gc();m=@timed certify_from_trace(x,c,tr)
            @assert !isnothing(m.value) && m.value.t==1
            w=filter(e->e.ok,event)
            @assert length(w)==c.v[1] && first(w).a.t==0 && last(w).b===m.value
            @assert all(w[k].b===w[k+1].a for k=1:length(w)-1)
            for e in w
                p=herm(e.a,e.b)
                @assert all(up(abs(evaluate(p[j],C((u.t-e.a.t)/(e.b.t-e.a.t)))-u.x[j])+2R(u.radius))<e.r[j]
                    for u in (e.a,e.inside...,e.b) for j=1:2)
            end
            push!(chains,[(e.a.t,e.b.t,e.g,e.k,e.ok) for e in event]);push!(norms,[e.r for e in w]);push!(ends,m.value)
            @assert all(isequal.(ends[1].x,m.value.x)) && ends[1].radius==m.value.radius
            println(io,join((rep,opt,m.time,m.bytes,counters[1],counters[2],searching[],c.v[1],c.v[2],c.v[6],c.v[5],maximum(e.k for e in w)),'\t'));flush(io)
        end
    end
    open("results/match-$i.txt","w") do f
        println(f,"decisions=",all(==(chains[1]),chains)," radii=",all(==(norms[1]),norms)," nodes=",length(pts))
    end
end
mkpath("results")
foreach(compare_worst,unique(parse.(Int,split(ENV["IDS"],','))))
