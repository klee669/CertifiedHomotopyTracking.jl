include("posteriori_piece_plain.jl")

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
const lbytes=zeros(Int,2); const lns=zeros(UInt64,2); const lcalls=zeros(Int,2)
const nentries=Ref(0)
function record(i,g,t)
    lns[i]+=time_ns()-t;lbytes[i]+=Base.gc_bytes()-g;lcalls[i]+=1
end
function exactL(L,ref)
    @assert size(L)==size(ref) && reinterpret(UInt64,vec(L))==reinterpret(UInt64,vec(ref))
    nentries[]+=length(L)
end
function install_L(reuse,meter; prefix_transform=identity)
    path=joinpath(dirname(Base.active_project()),"src","weighted_secant.jl")
    @assert bytes2hex(sha256(read(path)))=="fa1633bcd4e485c716846b86713c5af82bf2a747b4d588f35f05473d8800fbfe"
    l=readlines(path)
    pre=vcat(l[8:54],["pool=Main.Arena(Main.TM[],0); w=Main.pre_work(C,t); out=zeros(d)"],
        l[55:57],["f=Main.pooled_H(sys,xx,last(V),pool);Main.pooled_AF!(out,w,C,f);sub .= max.(sub,out)"],
        l[62:64],["Z=Main.reused_Z(sys,t,jac,C,ids)"],l[72:90])
    function block(old,new,i)
        body=reuse ? new : old
        !meter && return body
        verification=reuse ? vcat(["saved_L=L"],old,["Main.exactL(saved_L,L); L=saved_L"]) : String[]
        vcat(["g=Base.gc_bytes(); tic=time_ns()"],body,["Main.record($i,g,tic)"],verification)
    end
    sw=block(l[91:95],vcat(["if holomorphic_spatial","L=Main.bounds_sw(hh,C,ids,CC,RR)","else"],l[91:95],["end"]),2)
    Base.include_string(CHT,prefix_transform(join(vcat(pre,sw,l[96:154]),"\n")),path)
    reg=block(l[193:193],["L=Main.bounds_t(H,c.A,CC,RR)"],1)
    Base.include_string(CHT,join(vcat(l[182:192],reg,l[194:200]),"\n"),path)
end
function onceL(sys,pts,r,a,base)
    replay(sys,pts[1:2],true,nothing);GC.gc()
    fill!(lbytes,0);fill!(lns,0);fill!(lcalls,0);nentries[]=0
    m=@timed replay(sys,pts,true,nothing);check(m.value)
    isnothing(base) || @assert isequal(base,m.value)
    if a
        @assert sum(lcalls)==5391
        r && (@assert nentries[]==64lcalls[1]+512lcalls[2])
    end
    println((;r,a,seconds=m.time,bytes=m.bytes,gc=m.gctime,stagebytes=copy(lbytes),
        stagesecs=lns./1e9,calls=copy(lcalls),entries=nentries[]));flush(stdout)
    m.value
end
function mainL()
    sys,pts=fixed_inputs();base=nothing
    for (r,a) in ((true,true),(false,true),(false,false),(true,false),(true,false),(false,false))
        install_L(r,a);base=Base.invokelatest(onceL,sys,pts,r,a,base)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && mainL()
