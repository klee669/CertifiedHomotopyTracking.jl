# Cubic time jet with a bounded degree-four tail on the full proposal.
struct Tail4
    c::NTuple{5,AcbFieldElem}
    d::AcbFieldElem
end
Base.broadcastable(a::Tail4)=Ref(a)
_tail_scalar(a,s)=Tail4(ntuple(i->i==1 ? parent(a.d)(s) : zero(a.d),5),a.d)
Base.zero(a::Tail4)=_tail_scalar(a,0)
Base.one(a::Tail4)=_tail_scalar(a,1)
Base.:+(a::Tail4,b::Tail4)=Tail4(map(+,a.c,b.c),a.d)
Base.:-(a::Tail4)=Tail4(map(-,a.c),a.d)
Base.:-(a::Tail4,b::Tail4)=a+(-b)
for op in (:+,:-)
    @eval Base.$op(a::Tail4,s::Union{Number,AcbFieldElem})=Base.$op(a,_tail_scalar(a,s))
    @eval Base.$op(s::Union{Number,AcbFieldElem},a::Tail4)=Base.$op(_tail_scalar(a,s),a)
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
function _tail_power(a::Tail4,n::Integer)
    n < 0 && throw(DomainError(n,"negative exponent"))
    n == 0 && return one(a)
    n == 1 && return a
    # Preserve the interval tail at every product. A shorter multiplication
    # chain limits the repeated wrapping of complex rectangular coefficients.
    half = _tail_power(a,n >> 1)
    square = half*half
    isodd(n) ? square*a : square
end
Base.:^(a::Tail4,n::Integer)=_tail_power(a,n)
_tail_value(a::Tail4,u)=foldr((c,s)->c+u*s,a.c)
# Tail4 stores c0 + ... + c3*u^3 + c4(u)*u^4, u in d.
struct UnresolvedDivision <: Exception end

function Base.inv(b::Tail4)
    den = _tail_value(b,b.d)
    isfinite(den) && !Nemo.contains(den,0) || throw(UnresolvedDivision())
    b0,b1,b2,b3,_ = b.c
    isfinite(b0) && !Nemo.contains(b0,0) || throw(UnresolvedDivision())
    s0 = inv(b0)
    s1 = -s0*b1*s0
    s2 = -s0*(b1*s1+b2*s0)
    s3 = -s0*(b1*s2+b2*s1+b3*s0)
    p = Tail4((s0,s1,s2,s3,zero(b0)),b.d)
    # The exact first four coefficients of b*p are 1,0,0,0.
    # Its interval tail encloses (b*p-1)/u^4, including at zero by continuity.
    return Tail4((s0,s1,s2,s3,-(b*p).c[5]/den),b.d)
end
Base.:/(a::Tail4,b::Tail4) = a*inv(b)
Base.:/(a::Union{Number,AcbFieldElem},b::Tail4) = a*inv(b)
Base.:/(a::Tail4,b::Union{Number,AcbFieldElem}) = a*inv(_tail_scalar(a,b))
Base.:^(a::Tail4,n::Signed) = n < 0 ? _tail_power(inv(a),-big(n)) : _tail_power(a,n)
Base.literal_pow(::typeof(^),a::Tail4,::Val{p}) where p =
    p < 0 ? _tail_power(inv(a),-big(p)) : _tail_power(a,p)
