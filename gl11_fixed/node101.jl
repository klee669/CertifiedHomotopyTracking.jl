include("both1.jl")
const oldj=sys.compiled.func_Jx
const rgmod=parentmodule(typeof(oldj))
mkpath("results")
exj=rgmod.get_expression(oldj)
open(io->show(io,exj),"results/old-expr.txt","w")
opname(f)=f isa GlobalRef ? f.name : f isa Symbol ? f : f isa Function ? nameof(f) : nothing
op(e)=e isa Expr && e.head===:call ? opname(e.args[1]) : nothing
const arith=(:+, :*, :-, :^)
const countsJ=zeros(Int,4)
function count_expr!(d,e)
    e isa Expr || return
    if op(e) in arith;d[e]=get(d,e,0)+1;end
    foreach(c->count_expr!(d,c),e.args)
end
function ownedmul(x::AcbFieldElem,y::AcbFieldElem);Nemo.mul!(x,x,y);end
ownedmul(x,y)=x*y
function ownedadd(x::AcbFieldElem,y::AcbFieldElem);Nemo.add!(x,x,y);end
ownedadd(x,y)=x+y
function rewrite_scalar(e,d,seen)
    e isa Expr || return e,false
    o=op(e)
    if o in arith && haskey(seen,e)
        countsJ[1]+=1; o===:^ && (countsJ[2]+=1);return seen[e],false
    end
    if e.head!==:call;return e,false;end
    sub=[rewrite_scalar(c,d,seen) for c in e.args[2:end]]
    y=Expr(:call,e.args[1],(s[1] for s in sub)...)
    # Only a fresh, unshared sum/product may be overwritten. Powers and
    # arbitrary getters may return an input reference; never mutate those.
    own=o in (:+,:*) && length(sub)>=2
    if length(sub)==2 && own && sub[1][2]
        y=Expr(:call,GlobalRef(Main,o===:* ? :ownedmul : :ownedadd),sub[1][1],sub[2][1])
        countsJ[3]+=1
    end
    if o in arith && get(d,e,0)>1
        tmp=gensym(:common);seen[e]=tmp
        return Expr(:(=),tmp,y),false
    end
    y,own
end
function transform(e)
    e isa Expr || return e
    if op(e)===:create_array
        d=Dict{Expr,Int}();seen=Dict{Expr,Symbol}()
        foreach(c->count_expr!(d,c),e.args[6:end])
        countsJ[4]+=1
        return Expr(:call,e.args[1:5]...,(rewrite_scalar(c,d,seen)[1] for c in e.args[6:end])...)
    end
    Expr(e.head,(transform(c) for c in e.args)...)
end
const contextJ=parentmodule(typeof(oldj).parameters[3])
prep=@timed begin
    transformed=transform(exj)
    println("CIRCUIT ",countsJ," context=",contextJ);flush(stdout)
    @assert countsJ[1]>0 && countsJ[4]>0
    Core.eval(contextJ,transformed)
end
const newj=prep.value
function swapped(f)
    orig=sys.compiled
    cp=CH.CompiledHomotopy((i==2 ? f : getfield(orig,i) for i in 1:fieldcount(typeof(orig)))...)
    s=deepcopy(sys);s.compiled=cp;s
end
const Jn=Ref(0);const Jr=Ref(0)
exact(a::AcbFieldElem,b::AcbFieldElem)=ccall((:acb_equal,Nemo.libflint),Cint,(Ref{AcbFieldElem},Ref{AcbFieldElem}),a,b)!=0
matmatch(a,b)=size(a)==size(b) && all(exact.(a,b))
function dual(x,t,args...)
    a=oldj(x,t,args...);b=newj(x,t,args...);Jn[]+=1
    any(z->!iszero(radius(real(z)))||!iszero(radius(imag(z))),x) && (Jr[]+=1)
    @assert matmatch(a,b) "Jacobian mismatch at evaluation $(Jn[])"
    b
end
const snew=swapped(newj)
const saudit=swapped(dual)
const sel=Ref(0);const instrument=Ref(false);const nb=Ref(0);const nt=Ref(0.0)
const capture=Ref(false);const witnessed=Any[]
function node(t,x)
    s=sel[]==0 ? sys : sel[]==1 ? snew : saudit
    n=if instrument[]
        v=@timed CH._certify_trace_node(s,(;t,x);node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
        nb[]+=v.bytes;nt[]+=v.time;v.value
    else
        CH._certify_trace_node(s,(;t,x);node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
    end
    capture[] && push!(witnessed,n)
    n
end
function audit101()
    capture[]=true
    run(k)=begin sel[]=k;empty!(witnessed);v=execute(true,nothing,101);s,q,_,_=check(v,[],nothing);(copy(witnessed),s,q,copy(v.c.v)) end
    a,u,qa,ca=run(0);b,v,qb,cb=run(2)
    @assert ca==cb && ca[1:2]==[7,4] && qa==qb && u[1]==v[1] && matmatch(u[2],v[2]) && u[3]==v[3]
    @assert length(a)==length(b) && all(x.t==y.t && x.radius==y.radius && matmatch(x.x,y.x) && matmatch(x.A,y.A) && matmatch(x.v,y.v) for (x,y) in zip(a,b))
    @assert Jr[]>0
    println("AUDIT nodes=",length(a)," J=",Jn[]," ballinputs=",Jr[]," counts=",ca," links=6 q=",qa," prep=",prep.time);flush(stdout)
    capture[]=false;empty!(witnessed)
end
function bench101()
    audit101()
    open("results/times.tsv","w") do io
        println(io,"rep\tmode\tmeter\ttotal\tbytes\tnode_s\tnode_B\thc_s")
        for meter in (false,true)
            instrument[]=meter
            for rep=0:6, mode in (isodd(rep) ? (0,1) : (1,0))
                sel[]=mode;GC.gc();nb[]=0;nt[]=0
                m=@timed execute(true,nothing,101);v=m.value;check(v,[],nothing)
                @assert v.c.v==[7,4,17,0,0,11]
                rep>0 && println(io,join((rep,mode,meter,m.time,m.bytes,nt[],nb[],v.h.time),'\t'));flush(io)
            end
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    bench101()
end
