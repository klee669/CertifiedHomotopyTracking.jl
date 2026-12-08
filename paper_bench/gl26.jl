include("shared_online.jl")
roots=[Core.eval(Main,Meta.parse(l)) for l in readlines(joinpath(dir,"roots.txt"))]
mode=ENV["GL_MODE"]
function trial(x)
    if mode=="post"
        ok,n,b,s,c,t=dense_run(x)
        return ok,b,s,c,t
    end
    ok,b,s,c,_,node=shared_run(sys,x,dense_edge)
    return ok,b,s,c,Float64(node.t)
end
ids=haskey(ENV,"GL_IDS") ? parse.(Int,split(ENV["GL_IDS"],',')) : collect(parse(Int,get(ENV,"GL_FIRST","1")):length(roots))
for k in [0;ids]
    x=roots[k==0 ? first(ids) : k]
    GC.gc()
    println("BEGIN ",k);flush(stdout)
    try
        m=@timed trial(x)
        println("DONE ",k," ",join(m.value," ")," ",m.time," ",m.bytes)
    catch e
        e isa InterruptException && rethrow()
        println("ERROR ",k," ",sprint(showerror,e))
        e isa Union{BoundsError,MethodError,UndefVarError,KeyError,OutOfMemoryError} && rethrow()
    end
    flush(stdout)
end
