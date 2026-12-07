include("../bench.jl")
function setup(d)
    start=map(eachline(joinpath(d,"anchor"))) do line
        a,b=split(line); C(rat(a),rat(b))
    end
    n=length(start); @variables xx[1:n] tt ii
    vs=collect(xx)
    rows=map(eachline(joinpath(d,"terms"))) do line
        s=split(line); k=parse(Int,s[2]); a=Tuple(parse.(Int,s[3:n+2]))
        re,im=rat(s[end-1]),rat(s[end]); i=parse(Int,s[1])
        (i,k,a,C(re,im),(re+ii*im)*tt^k*prod(vs[j]^a[j] for j=1:n))
    end
    f=[sum(s[5] for s in rows if s[1]==i) for i=1:n]
    S=CH.make_edge_system(CH.compile_edge_homotopy(f,vs,[tt];const_vars=[ii]),[C(0)],[C(1)],[C(0,1)])
    S,[s[1:4] for s in rows],start
end
for tag in ARGS
    d=joinpath(@__DIR__,"cases",tag); S,terms,x=setup(d)
    for rep=0:3
        GC.gc(); t=time_ns()
        try
            m=@timed online(S,terms,x;initial_h=Rational{BigInt}(0.1))
            v=m.value
            println("ROW ",tag," ",rep," ",v.acc," ",v.rej," ",m.time," ",m.bytes)
            println("EP ",tag," ",join([string(real(z)," ",imag(z)) for z in ComplexF64.(v.root)]," "))
        catch e
            println("FAIL ",tag," ",(time_ns()-t)/1e9," ",sprint(showerror,e));break
        end
        flush(stdout)
    end
end
