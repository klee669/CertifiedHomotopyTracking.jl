include("coeffhd.jl")
function batchmid()
    ids=eachindex(starts);k=get(ENV,"MEM","0")=="1";mask[]=15;shift_mode[]=1;sel[]=1
    # Warm a full path, also compare baseline certificates for this one input.
    id=first(ids);v=execute(true,nothing,id);s,q,_,_=check(v,[],nothing)
    mask[]=0;ref=execute(true,nothing,id);ss,qq,_,_=check(ref,[],nothing)
    @assert s[1]==ss[1] && matmatch(s[2],ss[2]) && s[3]==ss[3] && q==qq
    mask[]=15;tag=basename(dir)
    b()=ccall(:meter_b,UInt64,());n()=ccall(:meter_n,UInt64,())
    open("results/cht-$tag-$(Int(k)).tsv","w") do io
        println(io,"id\tok\thc\twall\tbytes\tlibcB\tlibcN\ttubes\treject\tlinks\tq")
        for id in ids
            GC.gc()
            try
                b0=k ? b() : UInt64(0);n0=k ? n() : UInt64(0)
                m=@timed execute(true,nothing,id)
                db=k ? b()-b0 : 0;dn=k ? n()-n0 : 0
                v=m.value;_,q,_,_=check(v,[],nothing);c=v.c.v
                println(io,join((id,true,v.h.time,m.time,m.bytes,db,dn,c[1],c[2],c[1]-1,q),'\t'))
            catch e
                e isa InterruptException && rethrow()
                println(stderr,"FAILED ROOT ",id," ",sprint(showerror,e,catch_backtrace()))
                println(io,"$id\tfalse")
            end
            flush(io)
        end
    end
end
batchmid()
