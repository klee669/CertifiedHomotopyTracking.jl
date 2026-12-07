include("posteriori_aj_reuse.jl")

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

const piece_reuse=Ref(false)
const meter_piece=Ref(false)
const ph_ns=zeros(UInt64,2);const ph_b=zeros(Int,2);const calls=zeros(Int,2)
const saved=(UInt64[],UInt64[]);const cursor=zeros(Int,2)
function audit_vec(i,v)
    bits=reinterpret(UInt64,v)
    if piece_reuse[]
        k=cursor[i]
        @assert view(saved[i],k+1:k+length(bits))==bits
        cursor[i]=k+length(bits)
    else
        append!(saved[i],bits)
    end
end
start_phase()=(Base.gc_bytes(),time_ns())
function end_phase(i,b,t)
    ph_ns[i]+=time_ns()-t;ph_b[i]+=Base.gc_bytes()-b;calls[i]+=1
end

function install_pieces()
    path=joinpath(dirname(Base.active_project()),"src","weighted_secant.jl")
    @assert bytes2hex(sha256(read(path)))=="fa1633bcd4e485c716846b86713c5af82bf2a747b4d588f35f05473d8800fbfe"
    l=readlines(path)
    code=vcat(l[8:54],[
        "reuse=Main.piece_reuse[]; measure=Main.meter_piece[]",
        "if measure; zb,zt=Main.start_phase(); end",
        "pool=reuse ? Main.Arena(Main.TM[],0) : nothing",
        "if measure; Main.ph_ns[1]+=time_ns()-zt; Main.ph_b[1]+=Base.gc_bytes()-zb; zb,zt=Main.start_phase(); end",
        "w=reuse ? Main.pre_work(C,t) : nothing; out=zeros(d)",
        "if measure; Main.ph_ns[2]+=time_ns()-zt; Main.ph_b[2]+=Base.gc_bytes()-zb; end"
        ],l[55:57],[
        "if measure; zb,zt=Main.start_phase();end",
        "if reuse; f=Main.pooled_H(sys,xx,last(V),pool); else"],l[58:58],["end",
        "if measure; Main.end_phase(1,zb,zt); zb,zt=Main.start_phase();end",
        "if reuse; Main.pooled_AF!(out,w,C,f);else","for i in 1:d",
        "out[i]=up(real(evaluate_taylor(reduce(+, (f[l]*C[i,l] for l in 1:n)))))",
        "end;end","sub .= max.(sub,out)",
        "if measure; Main.end_phase(2,zb,zt);Main.audit_vec(1,out);end"
        ],l[62:64],["if measure; Main.audit_vec(2,Y);end","Z=Main.reused_Z(sys,t,jac,C,ids)"],l[72:154])
    # Keep the meter local in scope after the residual-pieces conditional.
    code=replace.(code,"if measure; Main.audit_vec(2,Y);end"=>"if Main.meter_piece[] && residual_pieces>1; Main.audit_vec(2,Y);end")
    Base.include_string(CHT,join(code,"\n"),path)
end

function run_pieces(sys,pts)
    base=nothing
    for r in (false,true)
        piece_reuse[]=r;replay(sys,pts[1:2],true,nothing)
    end
    for (r,profile) in ((false,true),(true,true),(false,false),(true,false),(true,false),(false,false))
        piece_reuse[]=r;meter_piece[]=profile
        fill!(calls,0);fill!(ph_b,0);fill!(ph_ns,0)
        GC.gc();t=@timed replay(sys,pts,true,nothing);check(t.value)
        if isnothing(base);base=t.value;else;@assert isequal(base,t.value);end
        if profile
            @assert calls==[41736,41736] && length.(saved)==(41736*8,5217*8)
            println((;compared=copy(cursor),saved_sizes=length.(saved)));flush(stdout)
            r && (@assert cursor[1]==41736*8 && cursor[2]==5217*8)
        end
        println((;reuse=r,profile,seconds=t.time,bytes=t.bytes,gc=t.gctime,ph_secs=ph_ns./1e9,ph_b=copy(ph_b),calls=copy(calls)));flush(stdout)
    end
end
function main_pieces()
    sys,pts=fixed_inputs();install_pieces();Base.invokelatest(run_pieces,sys,pts)
end
abspath(PROGRAM_FILE)==(@__FILE__) && main_pieces()
