function certify_root(x)
    empty!(event);c=TrialCounts(zeros(Int,6))
    a=time_ns()
    st=CH._refine_start_for_hc_trace(sys,x,0;radius=1e-8,tau=.125)
    tr=CH.collect_hc_trace(hom,ComplexF64.(st))
    b=time_ns()
    n=tr.success ? certify_from_trace(x,c,tr) : nothing
    w=filter(e->e.ok,event)
    ok=n!==nothing && n.t==1 && !isempty(w) && w[1].a.t==0 && w[end].b===n &&
        all(w[j].b===w[j+1].a for j=1:length(w)-1)
    (;ok,hc=(b-a)*1e-9,tubes=c.v[1],links=length(w)-1)
end
function batch()
    firstops[]=ndplan()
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
    x=readroot(first(ids)); certify_root(x)
    open("results/paths.tsv","w") do io
        println(io,"id\tok\tinclusive_s\thc_s\texclusive_s\tjulia_B\ttubes\tlinks")
        for id in ids
            x=readroot(id)
            m=@timed certify_root(x)
            z=m.value
            println(io,join((id,z.ok,m.time,z.hc,m.time-z.hc,m.bytes,z.tubes,z.links),'\t'))
            flush(io)
        end
    end
end
batch()
