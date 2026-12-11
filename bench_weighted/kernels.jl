const TM=CHT.TaylorModel3{AcbFieldElem,ArbFieldElem}
mutable struct Arena
    slots::Vector{TM}
    used::Int
end
struct PVal
    v::TM
    pool::Arena
end
Base.broadcastable(v::PVal)=Ref(v)
function slot(a::PVal)
    p=a.pool; i=(p.used+=1)
    if i>length(p.slots)
        cc=parent(a.v.rem)
        push!(p.slots,TM(ntuple(_->cc(),5)...,a.v.h))
    end
    p.slots[i]
end

# Evaluate exactly the same TM*TM formula and remainder as the package;
# only the five destination coefficients are supplied by the caller.
function pooled_mul!(o,a,b)
    cc=parent(a.rem); w=CHT._tm_interval_powers!(CHT._tm_workspace(cc),cc,a.h)
    for k=0:3
        dst=getfield(o,k+1)
        Nemo.mul!(dst,a.c0,getfield(b,k+1))
        for i=1:k
            CHT._addmul!(dst,getfield(a,i+1),getfield(b,k-i+1),w.tmp)
        end
    end
    Nemo.mul!(w.s4,a.c1,b.c3)
    CHT._addmul!(w.s4,a.c2,b.c2,w.tmp);CHT._addmul!(w.s4,a.c3,b.c1,w.tmp)
    Nemo.mul!(w.s5,a.c2,b.c3);CHT._addmul!(w.s5,a.c3,b.c2,w.tmp)
    Nemo.mul!(w.s6,a.c3,b.c3)
    Nemo.mul!(o.rem,w.s4,w.t4)
    CHT._addmul!(o.rem,w.s5,w.t5,w.tmp);CHT._addmul!(o.rem,w.s6,w.t6,w.tmp)
    poly!(p,v)=CHT._evaluate_poly!(p,v.c0,v.c1,v.c2,v.c3,w.t_int)
    ae,be=iszero(a.rem),iszero(b.rem)
    if !ae && !be
        poly!(w.pA,a);poly!(w.pB,b)
        Nemo.mul!(w.prop,w.pA,b.rem);CHT._addmul!(w.prop,w.pB,a.rem,w.tmp)
        CHT._addmul!(w.prop,a.rem,b.rem,w.tmp);Nemo.add!(o.rem,o.rem,w.prop)
    elseif !be
        poly!(w.pA,a);CHT._addmul!(o.rem,w.pA,b.rem,w.tmp)
    elseif !ae
        poly!(w.pB,b);CHT._addmul!(o.rem,w.pB,a.rem,w.tmp)
    end
end
function Base.:*(a::PVal,b::PVal)
    o=slot(a);pooled_mul!(o,a.v,b.v);PVal(o,a.pool)
end
function Base.:^(a::PVal,n::Integer)
    n>=0 || error("negative exponent")
    n==0 && return PVal(one(a.v),a.pool)
    v=a
    for _=2:n;v=v*a;end
    v
end
Base.one(a::PVal)=PVal(one(a.v),a.pool)
Base.zero(a::PVal)=PVal(zero(a.v),a.pool)
Base.:-(a::PVal)=PVal(-a.v,a.pool)
for (op,mut) in ((:+,:add!),(:-,:sub!))
    @eval function Base.$op(a::PVal,b::PVal)
        o=slot(a)
        for i=1:5;Nemo.$mut(getfield(o,i),getfield(a.v,i),getfield(b.v,i));end
        PVal(o,a.pool)
    end
end
for op in (:+,:-,:*)
    @eval begin
        Base.$op(a::PVal,b::Union{AcbFieldElem,Number})=PVal(Base.$op(a.v,b),a.pool)
        Base.$op(a::Union{AcbFieldElem,Number},b::PVal)=PVal(Base.$op(a,b.v),b.pool)
    end
end
function pooled_H(S,x,t,pool)
    pool.used=0
    r=S.compiled.func_H([PVal(v,pool) for v in x],PVal(t,pool),S.p_start...,S.p_end...,S.p_const...)
    [v.v for v in r]
end

function pre_work(C,t)
    cc=parent(t.rem); mid=CHT.get_mid.(C)
    (;mid,dev=C-mid,tmp=cc(),p=cc(),buf=ntuple(_->cc(),5),
      poly=[cc() for _=1:size(C,2)],u=CHT._tm_interval_powers!(CHT._tm_workspace(cc),cc,t.h).t_int)
end
function pooled_AF!(out,w,C,f)
    (;mid,dev,tmp,p,buf,poly,u)=w
    for (l,v) in pairs(f);CHT._evaluate_poly!(poly[l],v.c0,v.c1,v.c2,v.c3,u);end
    for i in eachindex(out)
        for l in eachindex(f)
            v=f[l]
            for s=1:4
                l==1 ? Nemo.mul!(buf[s],getfield(v,s),mid[i,l]) :
                    CHT._addmul!(buf[s],getfield(v,s),mid[i,l],tmp)
            end
            dest=l==1 ? buf[5] : p
            Nemo.mul!(dest,v.rem,C[i,l]);CHT._addmul!(dest,poly[l],dev[i,l],tmp)
            l==1 || Nemo.add!(buf[5],buf[5],p)
        end
        CHT._evaluate_poly!(p,buf[1],buf[2],buf[3],buf[4],u);Nemo.add!(p,p,buf[5])
        out[i]=Float64(abs(real(p)),RoundUp)
    end
end

function reused_Z(sys,t,jac,C,ids)
    cc=sys.CC
    d,n=size(C)
    h=t.h
    u=CHT._tm_interval_powers!(CHT._tm_workspace(cc),cc,h).t_int
    mid=CHT.get_mid.(C)
    dev=C-mid
    models=map(j->CHT._secant_jacobian_model(j,t),jac)
    polys=map(j->CHT._evaluate_poly!(cc(),j.c0,j.c1,j.c2,j.c3,u),models)
    buf=ntuple(_->cc(),5)
    p=cc(); tmp=cc()
    D=CHT.TaylorModel3(buf...,h)
    Z=zeros(d,d)
    for i=1:d,(k,q) in enumerate(ids)
        col=q==d+1 ? n+1 : (q+1)÷2
        for l=1:n
            v=models[l,col]
            for s=1:4
                if l==1
                    Nemo.mul!(buf[s],getfield(v,s),mid[i,l])
                else
                    CHT._addmul!(buf[s],getfield(v,s),mid[i,l],tmp)
                end
            end
            # rem*b + range(poly)*(b-mid(b)); retain both roundings.
            dest=l==1 ? buf[5] : p
            Nemo.mul!(dest,v.rem,C[i,l])
            CHT._addmul!(dest,polys[l,col],dev[i,l],tmp)
            l==1 || Nemo.add!(buf[5],buf[5],p)
        end
        imcol=q<=d && iseven(q)
        val=CHT.evaluate_taylor(CHT._local_parameter_tm_part(sys,D,imcol ? :imag : :real))
        Z[i,k]=Float64(abs(real(cc(i==k)-(imcol ? -val : val))),RoundUp)
    end
    Z
end

function coldot!(v,p,A,h,i,j,k)
    Nemo.zero!(v)
    for b in axes(A,2)
        Nemo.mul!(p,A[i,b],h[b,j,k])
        Nemo.add!(v,p,v)
    end
end
@inline function parts!(x,y,v)
    ccall((:acb_get_real,Nemo.libflint),Cvoid,(Ref{ArbFieldElem},Ref{AcbFieldElem}),x,v)
    ccall((:acb_get_imag,Nemo.libflint),Cvoid,(Ref{ArbFieldElem},Ref{AcbFieldElem}),y,v)
    for u in (x,y)
        ccall((:arb_abs,Nemo.libflint),Cvoid,(Ref{ArbFieldElem},Ref{ArbFieldElem}),u,u)
    end
end
function bounds_t(H,A,cc,rr)
    n=size(A,1);L=Array{Float64}(undef,n,n,n)
    p,v=cc(),cc();x,y=rr(),rr();two=rr(2)
    for k=1:n,j=1:n,i=1:n
        coldot!(v,p,A,H,i,j,k);parts!(x,y,v)
        Nemo.add!(x,x,y);Nemo.mul!(x,two,x)
        L[i,j,k]=Float64(x,RoundUp)
    end
    L
end
function bounds_sw(hh,C,ids,cc,rr)
    d,n=size(C);m=n+1
    H=reshape(cc.(hh),n,m,m)
    re,im=Array{Float64}(undef,d,m,m),Array{Float64}(undef,d,m,m)
    p,v=cc(),cc();x,y=rr(),rr()
    for k=1:m,j=1:m,i=1:d
        coldot!(v,p,C,H,i,j,k);parts!(x,y,v)
        re[i,j,k]=Float64(x,RoundUp);im[i,j,k]=Float64(y,RoundUp)
    end
    col(a)=a==d+1 ? m : (a+1)÷2
    imaginary(a)=a<=d && iseven(a)
    [(xor(imaginary(a),imaginary(b)) ? im : re)[i,col(a),col(b)] for i=1:d,a in ids,b in ids]
end

function rearrange_checks(src; first_only=false)
    lo=findfirst("Z=Main.reused_Z",src)
    hi=findfirst("w=copy(base)",src)
    bulk=src[first(lo):prevind(src,first(hi))]
    src=replace(src,bulk=>"")
    src=replace(src,"if residual_pieces>1"=>bulk*"\nif residual_pieces>1")
    replace(src,"sub .= max.(sub,out)"=>"""sub .= max.(sub,out)
       if $(first_only ? "j==0" : "j+1<residual_pieces")
           yp=min.(Y,sub); wp=copy(base)
           for _ in 1:6
               wp=max.(wp,(yp+Z*wp)./Float64(rho))
               if maximum(wp)>cap
                   @assert isnothing(on_linear_reject)
                   return skip(:linear_width_proposal)
               end
           end
       end""")
end

mutable struct PClock
    ns::Vector{UInt64}
    calls::Vector{Int}
end
PClock()=PClock(zeros(UInt64,3),zeros(Int,3))
measure(::Nothing,i,f,args...;kw...)=f(args...;kw...)
function measure(c::PClock,i,f,args...;kw...)
    t=time_ns(); v=f(args...;kw...); c.ns[i]+=time_ns()-t;c.calls[i]+=1;v
end

function jac_only(comp,cse,clock)
    src=comp.source; @assert !src.projective && isempty(src.const_vars)
    raw=if cse
        n=length(src.parameters)
        @variables t_var p_starts[1:n] p_ends[1:n]
        paths=Dict(p=>((1-t_var)*p_starts[i]+t_var*p_ends[i]) for (i,p) in enumerate(src.parameters))
        H=[Symbolics.substitute(f,paths) for f in src.equations]
        J=Symbolics.jacobian(H,src.variables)
        Symbolics.build_function(J,src.variables,t_var,p_starts...,p_ends...;expression=Val{false},cse=true)[1]
    else
        comp.func_Jx
    end
    function jac(x,t,pars...)
        if t isa CHT.TaylorModel3
            return measure(clock,1,raw,x,t,pars...)
        end
        comp.func_Jx(x,t,pars...)
    end
    CHT.CompiledHomotopy((s===:func_Jx ? jac : getproperty(comp,s) for s in fieldnames(typeof(comp)))...)
end

function compile_seed4_shear(m=5)
    @variables u v z l a b d cr
    # c can be complex; pass as a constant parameter with equal endpoints.
    g=cr
    S=(1+g^2)*u^2+2g*u*v+v^2
    F=[2*(u-a)-2m*l*S^(m-1)*u,2*(v-b)-2m*l*S^(m-1)*v,2*(z-d)+4l*z^3,z^4-S^m]
    compile_edge_homotopy(F,[u,v,z,l],[a,b,d,cr])
end

function shear_edge(sys,ns,compiled=compile_seed4_shear();verbose=true)
    CC=sys.CC
    dx,dy=(ComplexF64.(ns[2].x-ns[1].x))[1:2]
    swap=abs(dy)>abs(dx)
    slope=iszero(dx) && iszero(dy) ? 0im : swap ? dx/dy : dy/dx
    c=Complex(round(real(slope)*1024),round(imag(slope)*1024))/1024
    mapv(w)=begin
        i,j=swap ? (2,1) : (1,2)
        [w[i],w[j]-c*w[i],w[3:end]...]
    end
    Ssys=make_edge_system(compiled,[mapv(sys.p_start);CC(c)],[mapv(sys.p_end);CC(c)])
    verbose && println((;swap,c))
    Ssys,mapv
end

function node_link(sys,S,p,q,transform)
    t=S.CC(q.t)
    A=CHT.compute_preconditioner(S,q.x,t)
    B=CHT._acb_unit_box_vector(S.CC,S.RR,4)
    # Tighten both known roots by validated fixed-time Krawczyk images.
    function image(s,v)
        a=CHT.compute_preconditioner(s,v.x,s.CC(v.t))
        kval=CHT.krawczyk_operator(s,v.x,s.CC(v.t),v.radius,a,evaluate_H(s,v.x,s.CC(v.t)))
        @assert norm_inf(kval)<1
        v.x+s.CC(v.radius).*kval
    end
    pi=transform(image(sys,p))
    qi=image(S,q)
    for r in (8e-8,4e-8,2e-8,1e-8,5e-9,2e-9,1e-9)
        outer=q.x+B.*S.CC(r)
        all(contains.(outer,pi)) && all(contains.(outer,qi)) || continue
        first(krawczyk_test(S,q.x,t,r,A;rho=7//8)) && return true
    end
    false
end

function install_pair()
    path=joinpath(dirname(Base.active_project()),"src","weighted_secant.jl")
    @assert bytes2hex(sha256(read(path)))=="a9b68230cfb079190be9e305ac66d5e67687b9142017f2467f923770a3a97523"
    l=readlines(path)
    src=join(vcat(l[17:75],["pool=Main.Arena(Main.TM[],0); w=Main.pre_work(C,t); out=zeros(d)"],
        l[76:78],["f=Main.pooled_H(sys,xx,last(V),pool);Main.pooled_AF!(out,w,C,f);sub .= max.(sub,out)"],
        l[83:85],["Z=Main.reused_Z(sys,t,jac,C,ids)"],l[93:120],
        ["@assert holomorphic_spatial; L=Main.bounds_sw(hh,C,ids,CC,RR)"],l[126:184]),"\n")
    Base.include_string(CHT,replace(rearrange_checks(src;first_only=true),"_switched_secant("=>"_irred40_switch("))
    src=join(vcat(l[212:222],["L=Main.bounds_t(H,c.A,CC,RR)"],l[224:230]),"\n")
    Base.include_string(CHT,replace(src,"_weighted_secant_witness("=>"_irred40_witness("))
end

Base.:/(a::PVal,b::Integer)=PVal(a.v/b,a.pool)
