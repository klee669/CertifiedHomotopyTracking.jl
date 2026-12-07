include("posteriori_cost_profile.jl")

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

const use_reuse=Ref(false)
const call_count=Ref(0)
const bytes_z=Ref(0)
const ns_z=Ref(UInt64(0))
const expected_z=Matrix{Float64}[]
const audit=Ref(false)
function log_z(Z,b,t)
    ns_z[]+=time_ns()-t
    bytes_z[]+=Base.gc_bytes()-b
    call_count[]+=1
    if use_reuse[]
        @assert reinterpret(UInt64,vec(Z))==reinterpret(UInt64,vec(expected_z[call_count[]]))
    else
        push!(expected_z,copy(Z))
    end
end
function install_z()
    path=joinpath(dirname(Base.active_project()),"src","weighted_secant.jl")
    @assert bytes2hex(sha256(read(path)))=="fa1633bcd4e485c716846b86713c5af82bf2a747b4d588f35f05473d8800fbfe"
    l=readlines(path)
    code=vcat(l[8:64],["if Main.audit[]; zb=Base.gc_bytes(); zt=time_ns(); end",
        "if Main.use_reuse[]","Z=Main.reused_Z(sys,t,jac,C,ids)","else"],l[65:71],
        ["end","if Main.audit[]; Main.log_z(Z,zb,zt); end"],l[72:154])
    Base.include_string(CHT,join(code,"\n"),path)
end
function run_z(sys,pts)
    base=nothing
    for flag in (false,true)
        use_reuse[]=flag;replay(sys,pts[1:2],true,nothing)
    end
    for (flag,profile) in ((false,false),(true,false),(true,false),(false,false),(false,true),(true,true))
        use_reuse[]=flag; audit[]=profile;bytes_z[]=0;ns_z[]=0;call_count[]=0
        GC.gc()
        m=@timed replay(sys,pts,true,nothing)
        check(m.value)
        if isnothing(base);base=m.value;else;@assert isequal(base,m.value);end
        profile && (@assert call_count[]==5217)
        println((;flag,profile,secs=m.time,bytes=m.bytes,gc=m.gctime,calls=call_count[],zbytes=bytes_z[],zsecs=ns_z[]/1e9));flush(stdout)
    end
    @assert length(expected_z)==5217 && all(x->size(x)==(8,8),expected_z)
    println("Verified 333888 Z entries, all leaf boundaries and all links.")
end
function main_z()
    sys,pts=fixed_inputs();install_z();Base.invokelatest(run_z,sys,pts)
end
abspath(PROGRAM_FILE)==(@__FILE__) && main_z()
