const beta5=[(0,0),(1,0),(0,1),(2,0),(0,2)]
# Match expand36 term order and operations for just five coefficients.
function partial5(p,T)
    tb=[[PR(0),PR(0)] for _ in beta5]
    pow=[[PR(1);[p[j]^k for k=1:maximum(u[3][j] for u in terms36)]] for j=1:2]
    for (i,k,a,c) in terms36
        base=(k==0 ? PR(c) : k==1 ? T*c : T^k*c)
        for (s,b) in enumerate(beta5)
            any(j->b[j]>a[j],1:2) && continue
            q=base
            for j=1:2
                a[j]==b[j] && continue
                q=q*binomial(a[j],b[j])*pow[j][a[j]-b[j]+1]
            end
            tb[s][i]+=q
        end
    end
    tb
end
function exclude5(a,b,p,T,raw,g)
    A=make_degree(sys,p,T,a,b,g)
    pc(i,s)=sum(A[i,j]*raw[s][j] for j=1:2)
    B(q)=R(controls(q,:fast,:abs))
    y=[B(pc(i,1)) for i=1:2]
    d=[B(PR(Int(i==j))-pc(i,j+1)) for i=1:2,j=1:2]
    k=[B(pc(i,j+3)) for i=1:2,j=1:2]
    cap=[k[i,i]>0 ? up(inv(k[i,i])) : Inf for i=1:2]
    r=zeros(2)
    for z=1:100
        x=R.(r)
        # Round down: every admissible radius dominates each iterate.
        v=[down(y[i]+sum(d[i,j]*x[j]+k[i,j]*x[j]^2 for j=1:2)) for i=1:2]
        any(v.>cap) && return z
        all(v.<=r) && break
        r=max.(r,v)
    end
    0
end
function screen(a,b)
    p=herm(a,b);T=PR([C(a.t),C(b.t-a.t)]);raw=partial5(p,T)
    s=exclude5(a,b,p,T,raw,2)
    s,s==0 ? 0 : exclude5(a,b,p,T,raw,3)
end
