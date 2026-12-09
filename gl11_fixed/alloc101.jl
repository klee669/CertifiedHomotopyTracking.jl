include("both1.jl")
using Profile
function alloc101()
    f()=execute(true,nothing,101)
    check(f(),[],nothing)
    b()=ccall(:meter_b,UInt64,());n()=ccall(:meter_n,UInt64,())
    for i=1:2
        GC.gc(); b0=b();n0=n();v=@timed f();delta=b()-b0;calls=n()-n0
        _,q,_,_=check(v.value,[],nothing)
        println("PATH glibc=",delta," calls=",calls," Julia=",v.bytes," cert=",v.value.m.bytes," counts=",v.value.c.v," q=",q," rssKiB=",Sys.maxrss()÷1024)
    end
    GC.gc()
    Profile.Allocs.@profile sample_rate=0.001 f()
    bins=Dict{String,Int}()
    for a in Profile.Allocs.fetch().allocs
        key="external"
        for fr in a.stacktrace
            file=String(fr.file)
            if occursin("gl11_fixed/",file)||occursin("coarsened",file)||occursin("online_rouche",file)
                key=string(basename(file),":",fr.line,":",fr.func);break
            end
        end
        bins[key]=get(bins,key,0)+a.size
    end
    for (k,v) in first(sort!(collect(bins),by=last,rev=true),min(12,length(bins)))
        println("SITE ",round(100v/sum(values(bins));digits=1)," ",k)
    end
end
alloc101()
