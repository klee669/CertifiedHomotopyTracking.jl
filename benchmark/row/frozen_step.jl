# julia --project=/path/to/CHT frozen_step.jl frozen.txt
include(joinpath(dirname(Base.active_project()),"benchmark","arb_direct.jl"))
using Nemo
const lib = Nemo.libflint

function loadball(R,s)
    v=R(0)
    @assert ccall((:arb_load_str,lib),Cint,(Ref{ArbFieldElem},Cstring),v,s)==0
    ptr=ccall((:arb_dump_str,lib),Ptr{UInt8},(Ref{ArbFieldElem},),v)
    try
        @assert unsafe_string(ptr)==s
    finally
        ccall((:flint_free,lib),Cvoid,(Ptr{UInt8},),ptr)
    end
    v
end

# A polynomial in u with an interval coefficient for u^4. Products of higher
# degree are enclosed in that coefficient by Horner evaluation on the full
# domain, so this is valid on every subinterval, including the approved one.
struct Tail4
    c::NTuple{5,AcbFieldElem}
    d::AcbFieldElem
end
Base.broadcastable(a::Tail4)=Ref(a)
scalar(a,s)=Tail4(ntuple(i->i==1 ? parent(a.d)(s) : zero(a.d),5),a.d)
Base.zero(a::Tail4)=scalar(a,0)
Base.one(a::Tail4)=scalar(a,1)
Base.:+(a::Tail4,b::Tail4)=Tail4(map(+,a.c,b.c),a.d)
Base.:-(a::Tail4)=Tail4(map(-,a.c),a.d)
Base.:-(a::Tail4,b::Tail4)=a+(-b)
for op in (:+,:-)
    @eval Base.$op(a::Tail4,s::Union{Number,AcbFieldElem})=Base.$op(a,scalar(a,s))
    @eval Base.$op(s::Union{Number,AcbFieldElem},a::Tail4)=Base.$op(scalar(a,s),a)
end
Base.:*(a::Tail4,s::Union{Number,AcbFieldElem})=Tail4(map(z->z*s,a.c),a.d)
Base.:*(s::Union{Number,AcbFieldElem},a::Tail4)=a*s
function Base.:*(a::Tail4,b::Tail4)
    out=ntuple(_->zero(a.d),5)
    prod=zero(a.d)
    coeff=zero(a.d)
    function coef!(dst,k)
        lo=max(0,k-4)
        Nemo.mul!(dst,a.c[lo+1],b.c[k-lo+1])
        for i=lo+1:min(k,4)
            Nemo.mul!(prod,a.c[i+1],b.c[k-i+1])
            Nemo.add!(dst,dst,prod)
        end
    end
    tail=out[5]
    coef!(tail,8)
    for k=7:-1:4
        coef!(coeff,k)
        Nemo.mul!(prod,a.d,tail)
        Nemo.add!(tail,coeff,prod)
    end
    for k=0:3
        coef!(out[k+1],k)
    end
    Tail4(out,a.d)
end
include("rational.jl")
function binary_power(a::Tail4,n::Integer)
    n < 0 && return binary_power(inv(a),-big(n))
    n == 0 && return one(a)
    n == 1 && return a
    # Preserve the interval tail at every product. A shorter multiplication
    # chain limits the repeated wrapping of complex rectangular coefficients.
    half = binary_power(a,n >> 1)
    square = half*half
    isodd(n) ? square*a : square
end
Base.:^(a::Tail4,n::Integer)=binary_power(a,n)
value(a::Tail4,u)=foldr((c,s)->c+u*s,a.c)
value(a::AD.TaylorModel3,u)=arb_range(a,u)

function components(sys,X,T,A,r,B)
    n=length(X); cc=sys.CC
    f=evaluate_H(sys,X,T); j=evaluate_Jac(sys,X .+ B*r,T)
    Y=[reduce(+,(f[b]*(A[i,b]/r) for b=1:n)) for i=1:n]
    D=[reduce(+,(j[b,k]*A[i,b] for b=1:n))-cc(i==k) for i=1:n,k=1:n]
    Z=[reduce(+,(D[i,k]*B for k=1:n)) for i=1:n]
    Y,Z,D
end

function main(file)
    data=Dict(split(l,"=";limit=2) for l in readlines(file))
    bits=parse(Int,data["bits"]); sys=arb_surface(bits); cc,rr=sys.CC,sys.RR
    ball(s)=loadball(rr,s)
    z(s)=cc(ball.(split(s,"|"))...)
    raw(k)=reinterpret(Float64,parse(UInt64,data[k];base=16))
    r=cc(raw("r")); h=rr(raw("hmax")); u=cc(ball(data["sub"])); d=cc(ball(data["full"]))
    t=cc(ball(data["t"])); B=cc(rr("0 +/- 1"),rr("0 +/- 1"))
    coeff=[[z(data["P$i$j"]) for j=0:4] for i=0:3]
    @assert all(c->iszero(last(c)),coeff)
    A=[z(data["A$i$j"]) for i=0:3,j=0:3]
    # TM3 normally constructs its own outward enclosure of [0,h]. Install
    # exactly Rust's logged full-domain ball in this process's scratch cache.
    ws=AD._tm_interval_powers!(AD._tm_workspace(cc),cc,h)
    ws.t_int=d; ws.t2=d*d; ws.t4=ws.t2*ws.t2; ws.t5=ws.t4*d; ws.t6=ws.t4*ws.t2
    tm(c)=AD.TaylorModel3(c[1:4]...,cc(0),h)
    tcoef=[t,cc(1),cc(0),cc(0),cc(0)]
    Y,Z,D=components(sys,tm.(coeff),tm(tcoef),A,r,B)
    tf(c)=Tail4(Tuple(c),d)
    Y4,Z4,_=components(sys,tf.(coeff),tf(tcoef),A,r,B)
    # Combine unlike representations before range evaluation where possible:
    # the interval u^4 coefficient is converted into a uniform remainder.
    cv(q)=AD.TaylorModel3(q.c[1:4]...,q.c[5]*u^4,h)
    rows(v)=AD._box_norm.(value.(v,Ref(u)))
    legacy=[foldl((v,k)->v+D[i,k]*B,1:length(Y);init=Y[i]) for i in eachindex(Y)]
    rust=maximum(parse(Float64,last(split(data["row$i"],","))) for i=0:3)
    @assert parse(Float64,data["K"])==rust
    @assert maximum(rows(legacy))>0.875
    @assert maximum(rows(cv.(Y4)+Z))>0.875 && maximum(rows(Y+cv.(Z4)))>0.875
    @assert maximum(rows(Y4+Z4))<0.875
    println((;original_step_loop=rows(legacy),rust))
    println((;bits,t,r,h=raw("h"),full=d,sub=u))
    for (label,y,j) in ((:current,Y,Z),(:tail_residual,cv.(Y4),Z),
                          (:tail_defect,Y,cv.(Z4)),(:tail_both,Y4,Z4))
        println((;label,AF=rows(y),jac=rows(j),K=rows(y+j)))
    end
    @assert isequal(ws.t_int,d)
end
abspath(PROGRAM_FILE)==(@__FILE__) && main(only(ARGS))
