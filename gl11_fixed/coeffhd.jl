include("shiftbuf101.jl")
const mask=Ref(0)
const auditing=Ref(false)
const layers=Ref(false)
const totals=zeros(3);const sizes=zeros(Int,3);const calls=zeros(Int,3)
const equalities=zeros(Int,4)
function hdcompile(f,label)
    fill!(countsJ,0)
    m=@timed transform(rgmod.get_expression(f))
    println("EXPR ",label," counts=",countsJ," transform=",m.time)
    countsJ[1]>0 || return f
    Core.eval(parentmodule(typeof(f).parameters[3]),m.value)
end
const H0=sys.compiled.func_H
const D0=sys.compiled.func_dt
const H1=hdcompile(H0,"H")
const D1=hdcompile(D0,"dt")
function paired(f,g,i,args...)
    a=f(args...);b=g(args...);@assert matmatch(a,b);equalities[i]+=1;b
end
function nodesys(h,d)
    s=deepcopy(snew);cp=s.compiled
    s.compiled=CH.CompiledHomotopy((i==1 ? h : i==3 ? d : getfield(cp,i) for i in 1:fieldcount(typeof(cp)))...)
    s
end
const syshd=(snew,nodesys(H1,D0),nodesys(H0,D1),nodesys(H1,D1))
const sysaudit=nodesys((args...)->paired(H0,H1,1,args...),(args...)->paired(D0,D1,2,args...))
function node(t,x)
    s=auditing[] ? sysaudit : syshd[1+((mask[]>>1)&3)]
    n=CH._certify_trace_node(s,(;t,x);node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
    capture[] && push!(witnessed,n)
    n
end
mutable struct CoefWork
    bern::BernWork
    a::Poly
    b::Poly
    fac::Dict{Int,Poly}
end
CoefWork()=CoefWork(BernWork(),PR(0),PR(0),Dict{Int,Poly}())
function secondbuf(h,pow,(i,j),w)
    z=[PR(0),PR(0)]
    for row in 1:2,b in j:DEG-i
        haskey(h,(row,i,b)) || continue
        k=binomial(b,j);c=get!(() -> PR(k),w.fac,k)
        Nemo.mul!(w.a,h[row,i,b],c);Nemo.mul!(w.b,w.a,pow[b-j+1]);Nemo.add!(z[row],z[row],w.b)
    end
    z
end
function rawone(h,pow,b,w)
    mask[]&8==0 && return second(h,pow,b)
    ans=secondbuf(h,pow,b,w)
    if auditing[]
        foreach(polyeq,ans,second(h,pow,b));equalities[3]+=1
    end
    ans
end
macro part(i,e)
    esc(quote
        if layers[]
            local m=@timed $e
            totals[$i]+=m.time;sizes[$i]+=m.bytes;calls[$i]+=1;m.value
        else
            $e
        end
    end)
end
function boundsone(raw,b,A,w)
    ps=@part 2 [PR(Int(b==ntuple(z->Int(z==i),2)))-sum(A[i,j]*raw[j] for j=1:2) for i=1:2]
    z=@part 3 (mask[]&1==0 ? fm.(ps) : [reusefm(p,w.bern) for p in ps])
    if auditing[]
        orig=signedcoef(raw,b,A)
        @assert all(ccall((:arb_equal,Nemo.libflint),Cint,(Ref{ArbFieldElem},Ref{ArbFieldElem}),u,v)!=0 for (u,v) in zip(orig,z))
        equalities[4]+=length(z)
    end
    z
end
bsrc=replace(src[start2:prevind(src,stop2)],"function united("=>"function coefftube(",
             "cachedshift(p,T,path_plan[])"=>"chosen_shift(p,T,path_plan[])",
             "raw(s)=get!(() -> second(h,pow,BETA[s]),cache,BETA[s])"=>"wcoef=CoefWork();raw(s)=get!(() -> (@part 1 rawone(h,pow,BETA[s],wcoef)),cache,BETA[s])",
             "coeffs(s)=signedcoef(raw(s),BETA[s],A)"=>"coeffs(s)=boundsone(raw(s),BETA[s],A,wcoef)")
include_string(Main,bsrc)
include_string(Main,replace(srcU,"ok,_=dense_edge(a,b,r)"=>"ok,_=coefftube(a,b,interior,r)","function certify_interval("=>"function coeffinterval("))
function certify_interval(a,b,i,c)
    (mask[]&9!=0 || layers[]) ? coeffinterval(a,b,i,c) : plaininterval(a,b,i,c)
end
function runone(k)
    mask[]=k;GC.gc()
    m=@timed execute(true,nothing,101);v=m.value;s,q,_,_=check(v,[],nothing)
    @assert v.c.v==[7,4,17,0,0,11]
    (;s,q,sec=m.time,bytes=m.bytes)
end
same(a,b)=a.q==b.q && a.s[1]==b.s[1] && matmatch(a.s[2],b.s[2]) && a.s[3]==b.s[3]
function mainhd()
    shift_mode[]=1;sel[]=1;capture[]=true
    ref=runone(0);old=copy(witnessed);empty!(witnessed)
    auditing[]=true;b=runone(15);@assert same(ref,b) && length(old)==length(witnessed)
    @assert all(a.t==b.t && a.radius==b.radius && matmatch(a.x,b.x) && matmatch(a.A,b.A) && matmatch(a.v,b.v) for (a,b) in zip(old,witnessed))
    println("AUDIT ",equalities," nodes=",length(old)," q=",b.q)
    capture[]=false;auditing[]=false;empty!(witnessed)
    if get(ENV,"ONLY_METER","0")=="1"
        k=parse(Int,ENV["MEM_MODE"]);runone(k)
        # Take deltas around execution only; do not charge external link audits.
        for rep=1:2
            GC.gc();b0=ccall(:meter_b,UInt64,());n0=ccall(:meter_n,UInt64,())
            v=@timed execute(true,nothing,101)
            db=ccall(:meter_b,UInt64,())-b0;dn=ccall(:meter_n,UInt64,())-n0
            check(v.value,[],nothing)
            println("TRAFFIC ",k," ",rep," ",db," ",dn," ",v.bytes," ",Sys.maxrss()÷1024)
        end
        return
    end
    layers[]=true
    open("results/layers.tsv","w") do f
        println(f,"rep\tmode\tpart\tcalls\tsec\tbytes")
        for rep=0:4,k in (iseven(rep) ? (0,9) : (9,0))
            fill!(totals,0);fill!(sizes,0);fill!(calls,0)
            @assert same(ref,runone(k))
            rep==0 && continue
            for j=1:3;println(f,join((rep,k,j,calls[j],totals[j],sizes[j]),'\t'));end
        end
    end
    layers[]=false
    modes=[0,1,2,4,8,15]
    for k in modes;@assert same(ref,runone(k));end
    tm=Dict(k=>Float64[] for k in modes)
    open("results/modes.tsv","w") do f
        println(f,"rep\tmode\tsec\tbytes")
        for rep=1:12
            perm=circshift(modes,mod(rep-1,6));rep>6 && reverse!(perm)
            for k in perm
                v=runone(k);@assert same(ref,v);push!(tm[k],v.sec)
                println(f,join((rep,k,v.sec,v.bytes),'\t'));flush(f)
            end
        end
    end
    candidate=foldl(|,(k for k in (1,2,4,8) if median(tm[k])<median(tm[0]));init=0)
    open("results/confirm.tsv","w") do f
        println(f,"rep\tmode\tsec\tbytes")
        for rep=0:8,k in (isodd(rep) ? (0,candidate) : (candidate,0))
            v=runone(k);@assert same(ref,v);rep>0 && println(f,join((rep,k,v.sec,v.bytes),'\t'))
        end
    end
    write("results/selected.txt",string(candidate))
end
if abspath(PROGRAM_FILE)==@__FILE__;mainhd();end
