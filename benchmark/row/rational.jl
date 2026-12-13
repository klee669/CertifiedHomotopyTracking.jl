# Tail4 stores c0 + ... + c3*u^3 + c4(u)*u^4, u in d.
struct UnresolvedDivision <: Exception end

function Base.inv(b::Tail4)
    den = value(b,b.d)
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
Base.:/(a::Tail4,b::Union{Number,AcbFieldElem}) = a*inv(scalar(a,b))
Base.:^(a::Tail4,n::Signed) = n < 0 ? binary_power(inv(a),-big(n)) : binary_power(a,n)
Base.literal_pow(::typeof(^),a::Tail4,::Val{p}) where p =
    p < 0 ? binary_power(inv(a),-big(p)) : binary_power(a,p)

function reject_unresolved(kernel)
    return function (args...)
        try
            kernel(args...)
        catch err
            err isa UnresolvedDivision || rethrow()
            nothing
        end
    end
end
