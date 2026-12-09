const node_reuse_all=get(ENV,"GL11_NODE_REUSE","0")=="1"
if get(ENV,"GL11_SHIFT_BUFFER","0")=="1"
    @assert node_reuse_all
    include("shiftbuf101.jl")
    sel[]=1;shift_mode[]=1
    @assert !(capture[] || phase101[] || instrument[])
elseif node_reuse_all
    include("node101.jl")
    sel[]=1
else
    include("both1.jl")
end
function measure()
    ids=filter(i->(node_reuse_all || i!=1) && i!=101,parse(Int,ENV["FIRST"]):parse(Int,ENV["LAST"]))
    # Compile on one edge, not another measured full path.
    tr=trace_for(starts[first(ids)])
    pts=CH._prepare_trace_points(sys,tr.trace;time_map=CH._posteriori_default_time_map(sys.source))
    a,b=[node(Rational{BigInt}(p.t),p.x) for p in pts[1:2]]
    reuse_both[]=true;path_plan[]=plan()
    certify_interval(a,b,(),TrialCounts(zeros(Int,6)))
    precompile(certify_from_trace,(typeof(first(starts)),TrialCounts,typeof(tr)))
    precompile(execute,(Bool,Nothing,Int))
    mkpath("results")
    open("results/new-$(first(ids)).tsv","w") do f
        println(f,"id\tok\thc_s\tcert_s\ttubes\treject\tlinks\tmerged_nodes\tsplits\tbytes\thcbytes\tfullbytes\tqmax")
        for id in ids
            try
                GC.gc();m=@timed execute(true,nothing,id);v=m.value
                _,q,_,_=check(v,[],nothing)
                c=v.c.v
                println(f,join((id,true,v.h.time,v.m.time,c[1],c[2],c[1]-1,c[3],c[5],v.m.bytes,v.h.bytes,m.bytes,q),'\t'))
            catch e
                e isa InterruptException && rethrow()
                println(stderr,"root ",id,": ",sprint(showerror,e,catch_backtrace()))
                println(f,"$id\tfalse")
            end
            flush(f)
        end
    end
end
measure()
