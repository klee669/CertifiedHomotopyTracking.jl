function measure_root(problem,x)
    a=time_ns()
    trace=trace_from_root(problem,x)
    b=time_ns()
    result=certify_from_trace(problem,x,trace)
    (;ok=result.ok,hc=(b-a)*1e-9,tubes=length(result.tubes),links=length(result.links))
end
function batch()
    if NN==1
        # Pointwise check of every transverse coefficient against an independent binomial shift.
        p=[PR([C(1//2),C(1//4)])]; T=PR([C(1//4),C(1//8)])
        h,pow=prefixshift(p,T); w=CoefWork();v=C(1//2)
        for k=0:DEG
            lhs=evaluate(only(ndraw(h,pow,(k,),w)),v)
            rhs=sum((c*evaluate(T,v)^t*chooseint(e[1],k)*evaluate(only(p),v)^(e[1]-k)
                     for (_,t,e,c) in terms36 if e[1]>=k);init=C(0))
            @assert overlaps(lhs,rhs)
        end
    end
    roots=readlines(joinpath(dir,"roots.txt"))
    ids=parse.(Int,split(ENV["GL_IDS"],','))
    readroot(i)=Core.eval(Main,Meta.parse(roots[i]))
    x=readroot(first(ids)); certify_root(problem,x)
    open("results/paths.tsv","w") do io
        println(io,"id\tok\tinclusive_s\thc_s\texclusive_s\tjulia_B\ttubes\tlinks")
        for id in ids
            x=readroot(id)
            m=@timed measure_root(problem,x)
            z=m.value
            println(io,join((id,z.ok,m.time,z.hc,m.time-z.hc,m.bytes,z.tubes,z.links),'\t'))
            flush(io)
        end
    end
end
batch()
