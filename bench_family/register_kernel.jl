ringof(x::AcbFieldElem)=parent(x)
ringof(x::Reuse.Tail4)=parent(x.d)
asconstant(x::Reuse.Tail4,c)=Reuse.scalar(x,c)
asconstant(::AcbFieldElem,c)=c
registermul(a,b)=a*b
# Pure Arb uses the generic Tm<N> product, not the specialized reckless Tm5.
function registermul(a::Reuse.Tail4,b::Reuse.Tail4)
    err=zero(a.d); tmp=zero(a.d); dom=real(a.d)
    for k in 8:-1:5
        for i in k-4:4
            Nemo.mul!(tmp,a.c[i+1],b.c[k-i+1])
            Nemo.add!(err,err,tmp)
        end
        !iszero(err) && Nemo.mul!(err,err,dom)
    end
    out=ntuple(5) do j
        v=a.c[j]*b.c[1]
        for i in 1:j-1
            Nemo.mul!(tmp,a.c[j-i],b.c[i+1])
            Nemo.add!(v,v,tmp)
        end
        v
    end
    Nemo.add!(out[5],out[5],err)
    Reuse.Tail4(out,a.d)
end
