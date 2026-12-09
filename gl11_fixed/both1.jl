include("all_unified.jl")
function archived()
    rows=split.(readlines(joinpath(@__DIR__,"results","gated-links.tsv"))[2:end],'\t')
    [(parse(Rational{BigInt},s[1]),parse(Rational{BigInt},s[2]),parse(Int,s[3])) for s in rows]
end
function execute(opt,tr=nothing,id=1)
    reuse_both[]=opt;empty!(event);searching[]=0.0
    x=starts[id];c=TrialCounts(zeros(Int,6))
    h=@timed (isnothing(tr) ? trace_for(x) : tr);@assert h.value.success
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
    archive=length(old)==length(w) && all(old[i]==(e.a.t,e.b.t,length(e.inside)) for (i,e) in enumerate(w))
    matches=isnothing(ref) || (ref[1]==chain && all(isequal.(ref[2],n.x)) && ref[3]==n.radius)
    snap,maxq,archive,matches
end
function batch1()
    old=archived();mkpath("results")
    tr,_=deserialize(joinpath(@__DIR__,"results","gl11-root1-trace.jls"))
    ref=nothing
    open("results/frozen1.txt","w") do f
        for opt in (false,true)
            v=execute(opt,tr);s,q,a,m=check(v,old,ref);ref=s
            println(f,"opt=",opt," counts=",join(v.c.v,',')," archive=",a," matching=",m," q=",q);flush(f)
        end
    end
    ref,_,_,_=check(execute(false),old,nothing)
    check(execute(true),old,ref)
    open("results/1-path.tsv","w") do f
        println(f,"rep\topt\thc\tcert\ttotal\thcbytes\tcertbytes\tbytes\ttubes\treject\tlinks\tinside\tsplits\tcalls\tcontain\tarchive\tmatching")
        for rep=1:6,opt in (isodd(rep) ? (false,true) : (true,false))
            GC.gc();tm=@timed execute(opt);v=tm.value;_,q,a,m=check(v,old,ref)
            c=v.c.v
            println(f,join((rep,opt,v.h.time,v.m.time,tm.time,v.h.bytes,v.m.bytes,tm.bytes,c[1],c[2],c[1]-1,c[3],c[5],c[6],q,a,m),'\t'));flush(f)
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    batch1()
end
