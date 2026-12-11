const starts5=[parse.(Int,split(l)) for l in readlines(joinpath(dir,"starts.tsv"))]
function start5(cc,i)
    s=starts5[i][2:end];[cc(s[j],s[j+1]) for j=1:2:length(s)]
end
record5(xs...)=open(io->println(io,join(xs,'\t')),joinpath(dir,"five.tsv"),"a")
function rust5(i)
    f=joinpath(dir,"input-$i.json")
    s=read(`$(ENV["RUST_EXE"]) --jobs 1 --stats --arithmetic arb $f`,String)
    write(joinpath(dir,"end-rust-$i.log"),s)
    cap(p)=only(match(p,s).captures)
    ok=cap(r"\"failures\":(\d+)")=="0"
    path=parse(Float64,cap(r"\"time\":([.0-9eE+-]+)"))
    withprep=parse(Float64,cap(r"\"overheadtime\":([.0-9eE+-]+)"))
    count=ok ? parse(Int,cap(r"\"steplist\":\[(\d+)\]")) : -1
    (ok=ok,count=count,path=path,prep=withprep-path,s=s)
end
function eval5(i,k,mode)
    id=starts5[i][1]; x=start5(C,i); x53=start5(ds.CC,i)
    @assert all(iszero,Reuse.evaluate_H(ds,x53,ds.CC(0)))
    GC.gc()
    stamp=time_ns();hc=NaN
    try
        if mode===:post
            tr=trace_from_root(problem,x)
            boundary=time_ns();hc=(boundary-stamp)*1e-9
            r=certify_from_trace(problem,x,tr)
            finish=time_ns()
            ok=r.ok && length(r.links)==length(r.tubes)-1 && all(r.links)
            record5(i,id,k,mode,ok,length(r.tubes),(finish-stamp)*1e-9,hc,(finish-boundary)*1e-9,length(r.links),length(tr.trace))
            return ok ? r.endpoint : nothing
        elseif mode===:direct
            v=Reuse.arb_direct(ds,x53;max_bits=133,evaluator=ev)
            elapsed=(time_ns()-stamp)*1e-9;ok=v.status===:success && v.t==1
            record5(i,id,k,mode,ok,v.accepted,elapsed,0,elapsed,v.bits_used,v.status)
            return ok ? v.rootbox : nothing
        else
            r=rust5(i)
            record5(i,id,k,mode,r.ok,r.count,r.path,r.prep,r.path,0,0)
            return r.ok ? r.s : nothing
        end
    catch e
        finish=time_ns();elapsed=(finish-stamp)*1e-9
        record5(i,id,k,mode,false,-1,elapsed,hc,isfinite(hc) ? elapsed-hc : NaN,0,replace(sprint(showerror,e),'\n'=>' ','\t'=>' '))
        showerror(stderr,e,catch_backtrace());println(stderr);flush(stderr)
        nothing
    end
end
function check5(i,k,cache)
    j=cache[:direct]; p=cache[:post];s=cache[:rust]
    (isnothing(j)||isnothing(p)||isnothing(s)) && return
    unit=C(R("0 +/- 1"),R("0 +/- 1"))
    bb=[v+unit*C(p.radius) for v in p.x]
    # Rust prints decimal point estimates (not intervals); keep that audit
    # separate from the CHT interval containment test.
    xy=only(filter(x->startswith(x,"["),split(s,'\n')))
    vals=[split(strip(z)," + I*") for z in split(strip(xy,['[',']',' ']),',')]
    pt=[C(R(String(a)),R(String(b))) for (a,b) in vals]
    @assert length(pt)==n36
    rawdist=maximum(Float64.(abs.(pt-p.x)))
    for _=1:6
        A=CH.compute_preconditioner(ps,pt,C(1))
        pt=CH.get_mid_vec(pt-A*CH.evaluate_H(ps,pt,C(1)))
    end
    n=node(1//big(1),pt)
    same=false
    if !isnothing(n)
        same=all(contains.(bb,n.x.+unit*C(n.radius))) ||
             all(contains.(n.x.+unit*C(n.radius),bb))
    end
    # A failed sufficient containment test is recorded rather than forced.
    record5(i,starts5[i][1],k,:endpoint,all(contains.(C.(j),bb)),all(Nemo.overlaps.(C.(j),bb)),rawdist,
            maximum(Float64.(abs.(pt-p.x))),!isnothing(n),same,0)
    open(joinpath(dir,"post-end-$i.txt"),"w") do io
        for z in p.x; println(io,Float64(real(z))," ",Float64(imag(z))," ",p.radius);end
    end
end
function sample5()
    modes=(:post,:direct,:rust)
    for k=0:2, i in (k==0 ? (1:1) : (1:5))
        order=circshift(collect(modes),i%3)
        iseven(k) && reverse!(order)
        cache=Dict(mode=>eval5(i,k,mode) for mode in order)
        try
            check5(i,k,cache)
        catch err
            record5(i,starts5[i][1],k,:audit_error,sprint(showerror,err))
            showerror(stderr,err,catch_backtrace());println(stderr)
        end
        println("finished ",tag," start ",starts5[i][1]," round ",k);flush(stdout)
    end
end
sample5()
