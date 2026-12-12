# Benchmark format: exact FLINT dumps and round-trippable Float64 scalars.
# The problem and start ID are public inputs, not part of the path payload.
include("run.jl")
BLAS.set_num_threads(1)
const atlas=setup("jl-on";slp_H=true)
const ids=startswith(tag,"dense") ? [parse(Int,first(split(l))) for l in readlines(joinpath(dir,"starts.tsv"))] : [1]
const units=Dict{Int,AcbFieldElem}()
const systems=Dict{Tuple{Int,Int},typeof(sys)}()
const evalstep=evaluator(Reuse,Val(:plain),nothing,(s,y,t)->CH.evaluate_Jac(s,y,t),row_defect)
const rootfile=joinpath(dir,"checks")
mkpath(rootfile)

function dump_num(x)
    p=ccall((:arb_dump_str,Nemo.libflint),Ptr{UInt8},(Ref{ArbFieldElem},),x)
    try
        unsafe_string(p)
    finally
        ccall((:flint_free,Nemo.libflint),Cvoid,(Ptr{UInt8},),p)
    end
end
encode_x(x)=join((dump_num(real(z))*"|"*dump_num(imag(z)) for z in x),';')
function decode_x(text,bits)
    cc=AcbField(bits); rr=ArbField(bits)
    result=map(split(text,';')) do s
        a,b=split(s,'|')
        cc(Reuse.loadball(rr,String(a)),Reuse.loadball(rr,String(b)))
    end
    @assert length(result)==NN
    result
end
function save_node(io,n)
    println(io,join((numerator(n.t),denominator(n.t),n.radius,encode_x(n.x)),'\t'))
end
function read_node(io)
    a,b,r,x=split(readline(io),'\t')
    (;t=parse(BigInt,a)//parse(BigInt,b),radius=parse(Float64,r),x=decode_x(x,256))
end
function save_post(io,result,full)
    println(io,length(result.tubes))
    save_node(io,first(result.tubes).a)
    for e in result.tubes
        inside=full ? e.inside : ()
        println(io,join((e.g,length(inside),join(e.r,','),join(setdiff(e.chosen,degree2_ids),',')),'\t'))
        for n in inside;save_node(io,n);end
        save_node(io,e.b)
    end
end
function read_post(io)
    count=parse(Int,readline(io))
    a=read_node(io)
    edges=map(1:count) do _
        g,n,r,ids=split(readline(io),'\t';keepempty=true)
        high=isempty(ids) ? Int[] : parse.(Int,split(ids,','))
        interior=[read_node(io) for _=1:parse(Int,n)]
        (;g=parse(Int,g),interior,r=parse.(Float64,split(r,',')),high,b=read_node(io))
    end
    @assert eof(io)
    (;a,edges)
end
function read_direct(io)
    map(readlines(io)) do l
        a,b,c,d,e,f,g=split(l,'\t')
        bits=parse(Int,b)
        (;chart=parse(Int,a),bits,h=parse(Float64,c),full=parse(Float64,d),
            r=parse(Float64,e),reset=f=="true",x=decode_x(g,bits))
    end
end

function checked_node(n,velocity=true)
    @assert 0<n.radius<Inf && 0<=n.t<=1
    A=CH.compute_preconditioner(sys,n.x,C(n.t))
    ok,k=CH.krawczyk_test(sys,n.x,C(n.t),n.radius,A;rho=0.125)
    @assert ok
    v=velocity ? CH.compute_velocity(sys,n.x,C(n.t),A) : AcbFieldElem[]
    (;n...,A,v)
end

# Rebuild only the final selected bound. No radius proposals, no degree
# selection, no failed/superseded candidate tubes or numerical trace.
function check_post(data,start)
    a=checked_node(data.a)
    @assert a.t==0 && CH.norm_inf(a.x-start)<a.radius
    worst=0.0
    for e in data.edges
        b=checked_node(e.b);r=e.r
        @assert a.t<b.t && length(r)==NN && all(v->0<v<Inf,r)
        p=herm(a,b);T=PR([C(a.t),C(b.t-a.t)])
        last_t=a.t
        for n in e.interior
            @assert last_t<n.t<b.t
            checked_node(n,false)
            last_t=n.t
        end
        for n in (a,e.interior...,b)
            u=C((n.t-a.t)/(b.t-a.t))
            @assert all(j->up(abs(evaluate(p[j],u)-n.x[j])+2R(n.radius))<r[j],1:NN)
        end
        @assert e.g in (2,3)
        Q=make_degree(sys,p,T,a,b,2)
        A=e.g==2 ? Q : cubic_upgrade(sys,p,T,Q)
        h,pow=prefixshift(p,T);w=CoefWork()
        function column(s)
            beta=betas[s];raw=ndraw(h,pow,beta,w)
            [reusefm(PR(Int(beta==unitMI(i)))-sum(A[i,j]*raw[j] for j=1:NN),w.bern) for i=1:NN]
        end
        y=column(ix[zeroMI]);d=hcat((column(ix[unitMI(j)]) for j=1:NN)...)
        K=Matrix{ArbFieldElem}(undef,NN,length(betas))
        U=tail_upper(h,p);W=fm.(A)
        for (sidx,s) in enumerate(tail_ids), i=1:NN
            K[i,s]=sum(W[i,j]*U[j,sidx] for j=1:NN)
        end
        @assert all(in(tail_ids),e.high)
        for s in Iterators.flatten((degree2_ids,e.high));K[:,s]=column(s);end
        weights=ndweights(r)
        bound=[y[i]+sum(d[i,j]*R(r[j]) for j=1:NN)+sum(K[i,s]*weights[s] for s in higher) for i=1:NN]
        q=score(bound,r)
        @assert q<1
        worst=max(worst,q)
        a=b
    end
    @assert a.t==1
    (;worst,face=a.x,r=a.radius,chart=1)
end

function tight_common(s,t,x,chart,other)
    # Fail closed if a direct endpoint transfer needs a sharper isolator.
    cc=s.CC
    z=CH.get_mid.(cc.(x))
    for _=1:7
        A=CH.get_mid.(CH.compute_preconditioner(s,z,t))
        z=CH.get_mid.(z-A*CH.evaluate_H(s,z,t))
    end
    tiny=2.0^-100
    ok,k=CH.krawczyk_test(s,z,t,tiny;rho=.25)
    @assert ok
    box=z .+ cc(s.RR("0 +/- 1"),s.RR("0 +/- 1"))*cc(tiny)
    for v in (chart,other)
        image=rechart(box,chart.chart,v.chart,cc)
        @assert !isnothing(image) && CH.norm_inf(image-cc.(v.face))<v.r
    end
    box
end
function check_direct(data,start)
    tick=0;scale=2^46
    old=(;face=start,r=0.,box=start,chart=1)
    prev=nothing;hprev=1.;worst=0.;fallback=0
    for e in data
        @assert 53<=e.bits<=512 && 1<=e.chart<=NN+1 && 0<e.r<Inf
        @assert 0<e.h<=e.full<=1
        delta=round(Int,e.h*scale)
        @assert delta/scale==e.h && tick+delta<=scale
        s=get!(()->CH.system_with_precision(atlas[e.chart],e.bits),systems,(e.chart,e.bits))
        cc=s.CC; rr=s.RR
        B=get!(()->cc(rr("0 +/- 1"),rr("0 +/- 1")),units,e.bits)
        x=e.x; t=rr(tick/scale)
        @assert all(isequal.(x,CH.get_mid.(x)))
        A=CH.get_mid.(CH.compute_preconditioner(s,x,t))
        v=CH.get_mid.(CH.compute_velocity(s,x,t,A))
        if e.reset
            prev=nothing
        end
        # Reuse the actual accepted substep and full Taylor domain. Never
        # allow the evaluation of a larger trial to stand in for this step.
        onlystep=(s,X,T,A,r,B,h,steps)->evalstep(s,X,T,A,r,B,h,(e.h,))
        ans=Reuse.arb_extend(s,t,x,v,prev,hprev,(e.full,),A,e.r,B;evaluator=onlystep)
        @assert !isnothing(ans) && ans.step==e.h
        if tick==0
            @assert all(iszero,CH.evaluate_H(sys,start,C(0)))
        end
        image=rechart(cc.(old.box),old.chart,e.chart,cc)
        if isnothing(image) || !(CH.norm_inf(image-x)<e.r)
            @assert tick>0
            ok,k=CH.krawczyk_test(s,x,cc(t),e.r,A;rho=.25)
            inner=ok ? x .+ B*(cc(k)*cc(e.r)) : ans.face
            back=ok ? rechart(inner,e.chart,old.chart,cc) : nothing
            if isnothing(back) || !(CH.norm_inf(back-cc.(old.face))<old.r)
                fallback+=1
                tight_common(CH.system_with_precision(s,256),C(tick/scale),x,
                             (;chart=e.chart,face=x,r=e.r),old)
            end
        end
        worst=max(worst,ans.k)
        old=(;face=ans.face,r=e.r,box=ans.rootbox,chart=e.chart)
        prev=(x,v);hprev=e.h;tick+=delta
    end
    @assert tick==scale
    (;worst,old...,fallback)
end

function grow_direct(i)
    x=atlas[1].CC.(starts[i])
    recs=NamedTuple[]
    function record(chart,s,t,x,v,prev,hprev,A,r,unit,proposal,full,ans)
        push!(recs,(;chart,bits=precision(s.CC),step=ans.step,full,r,reset=isnothing(prev),x))
    end
    tm=@timed direct_path(atlas,x,true;record)
    w=tm.value
    @assert w.ok && length(recs)==w.steps
    (;data=recs,time=tm.time,bytes=tm.bytes,hc=0.,steps=w.steps,ntrial=w.builds,bits=w.bits,sw=w.switches)
end
function grow_post(prep,i)
    x=starts[i]
    hc=@timed trace_from_root(prep,x)
    cert=@timed certify_from_trace(prep,x,hc.value)
    w=cert.value
    @assert w.ok
    (;data=w,time=hc.time+cert.time,bytes=hc.bytes+cert.bytes,hc=hc.time,
      steps=length(w.tubes),ntrial=length(w.attempts),bits=256,sw=0)
end
function save_direct(io,recs)
    for e in recs
        println(io,join((e.chart,e.bits,e.step,e.full,e.r,e.reset,encode_x(e.x)),'\t'))
    end
end
const methods_pc=(:direct,:post,:allnodes)
pcfile(i,mode)=joinpath(rootfile,"$i-$mode.wit")
function generate(prep,i)
    d=grow_direct(i)
    println("GENERATED direct ",i," ",d.steps," ",d.time);flush(stdout)
    open(io->save_direct(io,d.data),pcfile(i,:direct),"w")
    p=grow_post(prep,i)
    println("GENERATED post ",i," ",p.steps," ",p.time);flush(stdout)
    for m in (:post,:allnodes)
        open(io->save_post(io,p.data,m==:allnodes),pcfile(i,m),"w")
    end
    open(joinpath(rootfile,"$i-gen.tsv"),"w") do io
        println(io,"id\tmode\tsteps\ttrials\tbits\tswitches\tgen_s\thc_s\tgen_bytes\tinterior")
        for (m,w) in ((:direct,d),(:post,p))
            inner=m==:post ? sum(length(e.inside) for e in p.data.tubes) : 0
            println(io,join((i,m,w.steps,w.ntrial,w.bits,w.sw,w.time,w.hc,w.bytes,inner),'\t'))
        end
    end
    nothing
end
function load_pc(i,m)
    open(m==:direct ? read_direct : read_post,pcfile(i,m))
end
function verify_pc(i,m,e)
    m==:direct ? check_direct(e,starts[i]) : check_post(e,starts[i])
end
function bench_pc(i)
    objects=Dict{Symbol,Any}()
    checks=Dict{Symbol,Any}()
    for m in methods_pc
        objects[m]=load_pc(i,m)
        checks[m]=verify_pc(i,m,objects[m])
        println("CHECK ",i," ",m," ",checks[m].worst);flush(stdout)
    end
    d=checks[:direct];p=checks[:post]
    @assert all(isequal.(p.face,checks[:allnodes].face)) && p.r==checks[:allnodes].r
    box=tight_common(sys,C(1),p.face,p,d)
    @assert all(isfinite,box)
    # Confirm a missing final interval cannot pass either verifier.
    if i==first(ids)
        for m in (:direct,:post)
            bad=m==:direct ? objects[m][1:end-1] : (;a=objects[m].a,edges=objects[m].edges[1:end-1])
            rejected=false
            try
                verify_pc(i,m,bad)
            catch ex
                ex isa AssertionError || rethrow()
                rejected=true
            end
            @assert rejected
        end
    end
    open(joinpath(rootfile,"$i-replay.tsv"),"w") do io
        println(io,"id\tmode\trep\tfile_bytes\tread_s\tverify_s\tverify_bytes\tgc_s\tworst\tfallback")
        for (rep,order) in enumerate((methods_pc,reverse(methods_pc),(:post,:direct,:allnodes)))
            for m in order
                GC.gc()
                rd=@timed load_pc(i,m)
                tm=@timed verify_pc(i,m,rd.value)
                @assert tm.value.worst==checks[m].worst
                extra=m==:direct ? tm.value.fallback : 0
                println(io,join((i,m,rep,filesize(pcfile(i,m)),rd.time,tm.time,tm.bytes,tm.gctime,
                                tm.value.worst,extra),'\t'));flush(io)
            end
        end
    end
    println("COMMON ENDPOINT ",i," verified");flush(stdout)
    box
end
function run_pc(prep)
    # Warm all kernel specializations, including any second chart, on the
    # first sample. Retain its HC/certification run only for compilation.
    if ARGS[2]!="replay"
        grow_direct(first(ids))
        grow_post(prep,first(ids))
    end
    boxes=Vector{Vector{AcbFieldElem}}()
    for i in ids
        try
            GC.gc()
            ARGS[2]=="replay" || generate(prep,i)
            push!(boxes,bench_pc(i))
        catch err
            println("FAILED ",tag," ",i);showerror(stdout,err,catch_backtrace());println();flush(stdout)
        end
    end
    @assert length(boxes)==length(ids)
    @assert all(!all(Nemo.overlaps.(boxes[i],boxes[j])) for i=1:length(boxes) for j=1:i-1)
    println("VERIFIED ",tag," ",length(boxes))
end
Base.invokelatest(run_pc,ARGS[2]=="replay" ? nothing : setup("post"))
