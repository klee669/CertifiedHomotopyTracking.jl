include("all_unified.jl")
function archived()
    rows=split.(readlines("archive/101-witness.tsv"),'\t')
    [(parse(Rational{BigInt},s[3]),parse(Rational{BigInt},s[4]),parse.(UInt64,s[6:7];base=16))
        for s in rows if s[2]=="interval"]
end
function execute(opt)
    reuse_both[]=opt;empty!(event);searching[]=0.0
    x=starts[101];c=TrialCounts(zeros(Int,6))
    h=@timed trace_for(x);@assert h.value.success
    m=@timed begin
        opt && (path_plan[]=plan())
        certify_from_trace(x,c,h.value)
    end
    (;h,m,c)
end
function check(v,old,ref)
    w=filter(e->e.ok,event);n=v.m.value
    @assert !isnothing(n) && n.t==1 && length(w)==v.c.v[1] && first(w).a.t==0 && last(w).b===n
    @assert all(w[i].b===w[i+1].a for i=1:length(w)-1)
    maxq=0.0
    for e in w
        p=herm(e.a,e.b)
        q=maximum(up((abs(evaluate(p[j],C((u.t-e.a.t)/(e.b.t-e.a.t)))-u.x[j])+2R(u.radius))/R(e.r[j]))
            for u in (e.a,e.inside...,e.b) for j=1:2)
        @assert q<1;maxq=max(maxq,q)
    end
    chain=[(e.a.t,e.b.t,e.g,e.k,e.ok,copy(e.r)) for e in event]
    snap=(chain,copy(n.x),n.radius)
    if !isnothing(ref)
        @assert ref[1]==chain && all(isequal.(ref[2],n.x)) && ref[3]==n.radius
    end
    @assert length(old)==length(w)==7 && all(old[i]==(e.a.t,e.b.t,collect(reinterpret(UInt64,e.r))) for (i,e) in enumerate(w))
    snap,maxq
end
function batch101()
    old=archived();ref=nothing;mkpath("results");warmed=execute(false);ref,_=check(warmed,old,nothing)
    warmed=execute(true);check(warmed,old,ref)
    open("results/101-path.tsv","w") do f
        println(f,"rep\topt\thc\tcert\ttotal\thcbytes\tcertbytes\tbytes\ttubes\treject\tlinks\tinside\tsplits\tcalls\tcontain")
        for rep=1:6,opt in (isodd(rep) ? (false,true) : (true,false))
            GC.gc();tm=@timed execute(opt);v=tm.value;_,q=check(v,old,ref)
            c=v.c.v
            println(f,join((rep,opt,v.h.time,v.m.time,tm.time,v.h.bytes,v.m.bytes,tm.bytes,c[1],c[2],c[1]-1,c[3],c[5],c[6],q),'\t'));flush(f)
        end
    end
end
batch101()
