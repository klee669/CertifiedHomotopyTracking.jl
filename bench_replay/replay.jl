include("../benchmark/row/tail4_row_path.jl")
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
include(abspath("results/rustjac.jl"))

function build(sys,line)
    ds=Dict(split(k,"=";limit=2) for k in split(line,'\t')[2:end])
    rr,cc=sys.RR,sys.CC
    ball(s)=Reuse.loadball(rr,s)
    z(s)=cc(ball.(split(s,"|"))...)
    r=cc(reinterpret(Float64,parse(UInt64,ds["r"];base=16)))
    d=cc(ball(ds["full"])); t=cc(ball(ds["t"]))
    B=cc(rr("0 +/- 1"),rr("0 +/- 1"))
    X=[Reuse.Tail4(ntuple(j->z(ds["P$i$(j-1)"]),5),d) for i=0:3]
    T=Reuse.Tail4((t,cc(1),cc(0),cc(0),cc(0)),d)
    A=[z(ds["A$i$j"]) for i=0:3,j=0:3]
    f=Reuse.evaluate_H(sys,X,T)
    Y=[reduce(+,(f[b]*(A[i,b]/r) for b=1:4)) for i=1:4]
    Z=row_defect(rustjac(X .+ B*r,T),A,B,cc,d)
    (;Y,Z,K=Y+Z,r=Float64(real(r)),t=Float64(real(t)),d)
end

function replay(sys)
    variants=Dict(53=>sys); tries=builds=nacc=disagree=0
    st=rr=cc=nothing; bits=0
    targets=Tuple{Int,String}[]
    for line in eachline("results/states")
        if startswith(line,"BUILD\t")
            bits=parse(Int,match(r"bits=(\d+)",line)[1])
            s=get!(() -> Reuse.AD.system_with_precision(sys,bits),variants,bits)
            st=build(s,line);rr,cc=s.RR,s.CC;builds+=1
        elseif startswith(line,"TRY\t")
            _,sub,target,hs,ry,rz,rk=split(line,'\t')
            u=cc(Reuse.loadball(rr,sub))
            mag(Q)=Reuse.norm_inf(Reuse.value.(Q,Ref(u)))
            k=mag(st.K); accepted=parse(Float64,rk)<=0.875
            tries+=1
            if (k<0.875)!=accepted
                disagree+=1
                disagree==1 && println("FIRST_DECISION ",(;accepted_before=nacc,builds,tries,bits,st.t,st.r,h=parse(Float64,hs),rust_y=ry,julia_y=mag(st.Y),rust_z=rz,julia_z=mag(st.Z),rust_k=rk,julia_k=k))
            end
            if accepted
                nacc+=1;push!(targets,(bits,String(target)))
            end
        end
    end
    @assert nacc==21346
    println("FROZEN ",(;builds,tries,nacc,disagree));flush(stdout)
    targets
end

function main()
    BLAS.set_num_threads(1)
    sys=Reuse.arb_surface(53); cc=sys.CC; x=cc.([1,0,1,0.25])
    for v in (x,cc.([1+2im,-3+im,2-im,1+im]))
        @assert all(isequal.(cc.(Reuse.evaluate_Jac(sys,v,cc(0))),rustjac(v,cc(0))))
    end
    targets=replay(sys)
    c=sys.compiled
    sys.compiled=typeof(c)((i==2 ? rustjac : getfield(c,i) for i in 1:fieldcount(typeof(c)))...)
    ev=evaluator(Reuse,Val(:plain),nothing,(s,x,t)->rustjac(x,t),row_defect)
    index=Ref(0); common=Ref(0)
    open("results/partition.tsv","w") do io
        function obs(s,t,x,v,prev,hprev,A,r,B,p,d,a)
            i=(index[]+=1)
            jl=Float64(t)+a.step
            if i<=length(targets)
                b,raw=targets[i]
                rr=ArbField(b); target=Reuse.loadball(rr,raw)
                same=isequal(target,rr(jl))
                if common[]==i-1
                    if same
                        common[]+=1
                    else
                        println("FIRST_PARTITION ",(;i,julia_t=jl,rust_t=Float64(target),rust_raw=raw,julia_h=a.step,r,t_left=Float64(t),a.k))
                    end
                end
                println(io,i,'\t',jl,'\t',raw,'\t',same)
            else
                println(io,i,'\t',jl,"\tNA\tfalse")
            end
        end
        res=Reuse.arb_direct(sys,x;max_bits=85,evaluator=ev,observe=obs)
        println("INDEPENDENT ",(;res.status,res.t,res.accepted,res.builds,res.bits_used,res.raises,common_prefix=common[],rust=length(targets)))
        @assert res.accepted==index[]
    end
end
main()
