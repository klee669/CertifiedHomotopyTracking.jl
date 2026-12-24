# Section 5.1. Positive diagonal branch, h = 1 + (m-1)t. Julia stdlib only.
# Hauenstein and Liddell, Procedure 2 for H=((y1*y2-m+(m-1)s), y1-y2) on (y,y).
# q=m-(m-1)s increases from 1 to m. All tracker decisions are certified
# by integer interval arithmetic with outward rounding on a 2^-2048 grid.
using Printf
const S = big(1) << 2048
struct Box
    lo::BigInt
    hi::BigInt
end
point(n) = Box(n*S, n*S)
Base.:+(a::Box,b::Box) = Box(a.lo+b.lo,a.hi+b.hi)
Base.:-(a::Box,b::Box) = Box(a.lo-b.hi,a.hi-b.lo)
Base.abs(a::Box) = Box(max(big(0),a.lo,-a.hi),max(abs(a.lo),abs(a.hi)))
function Base.:*(a::Box,b::Box)
    @assert min(a.lo,b.lo) >= 0
    Box(fld(a.lo*b.lo,S),cld(a.hi*b.hi,S))
end
function Base.:/(a::Box,b::Box)
    @assert a.lo >= 0 && b.lo > 0
    Box(fld(a.lo*S,b.hi),cld(a.hi*S,b.lo))
end
const alpha0 = let j=isqrt(17*S*S)
    (point(13)-point(3)*Box(j,j+1))/point(4)
end
alpha(q,y) = abs(y*y-q)/(point(4)*y*y)

function modified_newton(m::Integer)
    @assert m > 1
    q = y = point(1)
    target = point(m)
    refine = alpha0/point(6)
    advance = alpha0/point(3)
    steps = updates = 0
    while true
        while alpha(q,y).lo > refine.hi
            y = (y+q/y)/point(2)
            updates += 1
        end
        @assert alpha(q,y).hi <= refine.lo
        candidate = q + point(4)*y*y*(advance-alpha(q,y))
        steps += 1
        if candidate.lo > target.hi
            @assert alpha(target,y).hi <= advance.lo
            return steps, updates
        end
        @assert q.hi < candidate.lo && candidate.hi < target.lo
        q = candidate
        @assert alpha(q,y).hi < alpha0.lo
    end
end

# score sums the scaled residual and Jacobian majorant through degrees 6 and 4.
function score(v)
    b=39//40
    20*(5*v^4/4+v^5/2+v^6/4)+2*(v+v^2/2+v^3/2)/b^3+3*(v^2+v^3+5*v^4/4)/b^4+4*(v^3+3*v^4/2)/b^5+5*v^4/b^6
end
function root()
    l=big(0); h=S
    while h-l>1
        a=(l+h)>>1
        if score(a//S)<3//4
            l=a
        else
            h=a
        end
    end
    @assert score(l//S)<3//4<score(h//S)
    Box(l,h)
end
const V3=root()
function track(m,q)
    y=old=h=point(1); target=point(m); p=0
    v=q==0 ? point(3)/point(160) : V3
    while true
        while true
            e=abs(y*y-h)
            # beta/r < 1/8 - (40/39)^2 + 1, and |YF| <= y/320
            a=e*point(20*8*39^2)-point(9*39^2-8*40^2)*y*y
            b=e*point(160)-old*y
            if a.hi<0 && b.hi<=0
                break
            end
            @assert a.lo>=0 || b.lo>0
            d=h-y*y; y=y+Box(fld(d.lo*S,d.lo<0 ? 2*old.lo : 2*old.hi),cld(d.hi*S,d.hi<0 ? 2*old.hi : 2*old.lo)); @assert y.lo>0
        end
        h.lo==target.lo && return p
        old=y
        next=h+point(2)*y*y*v
        @assert next.lo>h.hi
        if next.lo>target.hi
            v=(target-h)/(point(2)*y*y)
            h=target
        else
            @assert next.hi<target.lo
            h=next
        end
        if q==3
            y=y*(point(1)+v-v*v/point(2)+v*v*v/point(2))
        end
        p+=1
    end
end

# For the pair (x1*x2-h,x1-x2), gamma_E=1/(2 sqrt(2)y), speed_E=sqrt(2)/(2y)
# in h. Thus HL alpha and its step in h reduce to the scalar recurrence.
# The two equal components of Y*F are (y^2-h)/(2y).
# DMS inverse norm after degree scaling:
cond(h,y,R,C)=sqrt(C+h*h)/min(R,y*(1+2h)/(1+2y*y))
# DMS 2012 author manuscript (1.1)-(1.4). eps=0.04999.
# Choose midpoint of each admissible range before clipping to endpoint.
# h' from atan(h'/sqrt(5/2))-atan(h/sqrt(5/2))=a, or ||y^2-h'|-|y^2-h||=b.
# z=(1,y,y), reciprocal scaled singular values in cond above.
function dms(T)
    ep=T(4999)/100000; mid=(20ep^2+ep)/10; R=sqrt(T(2))
    C=T(5)/2; B=sqrt(C)
    h=y=one(T); p=0; counts=Int[]
    for k=1:8
        target=T(10^k)
        while true
            yy=y*y
            mu=cond(h,y,R,C)
            a=mid/(R*mu)
            b=a*y*(1+2h)/R
            e=abs(yy-h)
            @assert e<b
            # First upward crossing of phi. Before the kink phi never exceeds e/(sqrt(2)*y*(1+2h)).
            hp=yy+e+b
            t=tan(a)
            hs=h*t>=B ? T(Inf) : (h+B*t)/(1-h*t/B)
            hn=min(hp,hs,target)
            @assert hn>h
            ratio1=atan(B*(hn-h)/(C+h*hn))*R*mu
            ratio2=abs(abs(yy-hn)-e)*2R*mu/(R*y*(1+2h))
            @assert max(ratio1,ratio2)<ep/5
            if hn<target
                @assert max(ratio1,ratio2)>4ep^2
            end
            v=(yy-hn)/(2y*(1+2hn))
            yn=(y-v)/(1+2y*v)
            @assert yn>0 && abs(yn*yn-hn)*cond(hn,yn,R,C)/(R*yn*(1+2hn))<ep^2/(2R)
            if hn==target
                push!(counts,p+1)
                break # resume from previous unshortened point for next target
            end
            h=hn;y=yn;p+=1
        end
    end
    counts
end
d=dms(Float64); @show d
@assert d==setprecision(128) do; dms(BigFloat); end
out = joinpath(@__DIR__, "results", "generated", "mixed.csv")
mkpath(dirname(out))
open(out,"w") do io
    println(io,"m,P0,P3,HL,DMS,L,LHL,P0_L,P3_L,HL_LHL")
    for k=1:8
        m=10^k; a=track(m,0);b=track(m,3);c=modified_newton(m)[1];L=log(m)/2
        @printf(io,"%d,%d,%d,%d,%d,%.10f,%.10f,%.4f,%.4f,%.4f\n",m,a,b,c,d[k],L,L/2,a/L,b/L,2*c/L)
    end
end
println("Wrote $out")
