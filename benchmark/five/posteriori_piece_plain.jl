include("posteriori_piece_reuse.jl")

function swap_plain(reuse)
    path=joinpath(dirname(Base.active_project()),"src","weighted_secant.jl")
    @assert bytes2hex(sha256(read(path)))=="fa1633bcd4e485c716846b86713c5af82bf2a747b4d588f35f05473d8800fbfe"
    l=readlines(path)
    pre=reuse ? vcat(l[8:54],["pool=Main.Arena(Main.TM[],0); w=Main.pre_work(C,t); out=zeros(d)"],
        l[55:57],["f=Main.pooled_H(sys,xx,last(V),pool);Main.pooled_AF!(out,w,C,f);sub .= max.(sub,out)"],
        l[62:64]) : l[8:64]
    Base.include_string(CHT,join(vcat(pre,["Z=Main.reused_Z(sys,t,jac,C,ids)"],l[72:154]),"\n"),path)
end
function plain_once(sys,pts,r,base)
    replay(sys,pts[1:2],true,nothing); GC.gc()
    m=@timed replay(sys,pts,true,nothing);check(m.value)
    isnothing(base) || @assert isequal(base,m.value)
    println((;r,seconds=m.time,bytes=m.bytes,gctime=m.gctime));flush(stdout)
    m.value
end
function main_plain()
    sys,pts=fixed_inputs();base=nothing
    for r in (false,true,true,false)
        swap_plain(r)
        base=Base.invokelatest(plain_once,sys,pts,r,base)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && main_plain()
