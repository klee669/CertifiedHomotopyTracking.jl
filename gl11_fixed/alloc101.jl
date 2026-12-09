include("both1.jl")
using Profile
function alloc101()
    f()=execute(true,nothing,101)
    check(f(),[],nothing)
    b()=ccall(:meter_b,UInt64,());n()=ccall(:meter_n,UInt64,())
    for i=1:0
        GC.gc(); b0=b();n0=n();v=@timed f();delta=b()-b0;calls=n()-n0
        _,q,_,_=check(v.value,[],nothing)
        println("PATH glibc=",delta," calls=",calls," Julia=",v.bytes," cert=",v.value.m.bytes," counts=",v.value.c.v," q=",q," rssKiB=",Sys.maxrss()÷1024)
    end
    GC.gc()
    Profile.Allocs.@profile sample_rate=0.005 f()
    bins=Dict{String,Int}()
    phases=Dict{String,Int}()
    for a in Profile.Allocs.fetch().allocs
        fs=[String(fr.file)*":"*string(fr.func) for fr in a.stacktrace]
        has(s)=any(x->occursin(s,x),fs)
        phase=has("trace_for") ? "hc" : has("united") ? "tube" : (has("_certify_trace_node") || has(":node")) ? "node" : has("plan") ? "plan" : "other"
        phases[phase]=get(phases,phase,0)+a.size
        key="external"
        for fr in a.stacktrace
            file=String(fr.file)
            if occursin("gl11_fixed/",file)||occursin("paper_bench/",file)||occursin("CertifiedHomotopyTracking.jl/src/",file)||file=="string"
                key=string(basename(file),":",fr.line,":",fr.func);break
            end
        end
        bins[key]=get(bins,key,0)+a.size
    end
    for (k,v) in phases;println("PHASE ",k," ",round(100v/sum(values(phases));digits=1));end
    for (k,v) in first(sort!(collect(bins),by=last,rev=true),min(12,length(bins)))
        println("SITE ",round(100v/sum(values(bins));digits=1)," ",k)
    end
end
alloc101()
