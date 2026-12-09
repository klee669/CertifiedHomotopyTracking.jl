include("afterjx.jl")
const shift_mode=Ref(0)
const checked=Ref(0)
const coeff_checked=Ref(0)
function bufferedshift(p,T,ops)
    h=Dict{Tuple{Int,Int,Int},Poly}()
    xp=[p[1]^k for k=0:DEG];tp=[T*v for v in xp]
    scalar=PR(0);tmp=PR(0)
    for (row,i,b,k,j,c) in ops
        key=(row,i,b)
        # Match Nemo's poly * scalar via the same poly * constant-poly kernel.
        Nemo.setcoeff!(scalar,0,c)
        src=(k==0 ? xp : tp)[j+1]
        if haskey(h,key)
            Nemo.mul!(tmp,src,scalar)
            dst=h[key];Nemo.add!(dst,dst,tmp)
        else
            dst=PR(0);Nemo.mul!(dst,src,scalar);h[key]=dst
        end
    end
    h,[p[2]^k for k=0:DEG]
end
function polyeq(f,g)
    @assert Nemo.degree(f)==Nemo.degree(g)
    for i in 0:Nemo.degree(f)
        @assert exact(coeff(f,i),coeff(g,i));coeff_checked[]+=1
    end
end
function chosen_shift(p,T,ops)
    shift_mode[]==0 && return cachedshift(p,T,ops)
    h,w=bufferedshift(p,T,ops)
    if shift_mode[]==2
        original,pow=cachedshift(p,T,ops)
        @assert keys(h)==keys(original)
        foreach(k->polyeq(h[k],original[k]),keys(h))
        foreach(polyeq,w,pow)
        checked[]+=1
    end
    h,w
end
src=read(joinpath(@__DIR__,"unified.jl"),String)
start2=first(findfirst("function united(",src));stop2=first(findnext("# Use the same coarsening",src,start2))
# Wall-time runs use the original verifier without nested timing macros.
include_string(Main,replace(src[start2:prevind(src,stop2)],"cachedshift(p,T,path_plan[])"=>"chosen_shift(p,T,path_plan[])"))
include_string(Main,replace(body,"cachedshift(p,T,path_plan[])"=>"chosen_shift(p,T,path_plan[])"))
function certify_interval(a,b,i,c)
    if phase101[]
        @cost101 7 inner101(a,b,i,c)
    else
        plaininterval(a,b,i,c)
    end
end
include_string(Main,replace(srcU,"ok,_=dense_edge(a,b,r)"=>"ok,_=united(a,b,interior,r)","function certify_interval("=>"function plaininterval("))
function testbuf()
    sel[]=1;capture[]=false
    baseline=nothing
    for k in (0,2)
        shift_mode[]=k;v=execute(true,nothing,101)
        s,q,_,_=check(v,[],nothing);@assert v.c.v==[7,4,17,0,0,11]
        if k==0
            baseline=(s,q)
        else
            b,bq=baseline
            @assert b[1]==s[1] && matmatch(b[2],s[2]) && b[3]==s[3] && q==bq
            @assert checked[]==11
            println("VERIFIED ",checked[]," candidates ",coeff_checked[]," acb coefficients q=",q)
        end
    end
    open("results/shiftbuf.tsv","w") do io
        println(io,"rep\tmode\tmeter\ttotal\tbytes\thc\tnode\tnodeB\ttube\ttubeB\tshift\tshiftB")
        for meter in (false,true)
            phase101[]=meter;instrument[]=meter
            for rep=0:(meter ? 4 : 10), k in (isodd(rep) ? (0,1) : (1,0))
                GC.gc();shift_mode[]=k;nt[]=0;nb[]=0;fill!(phT,0);fill!(phB,0)
                m=@timed execute(true,nothing,101);v=m.value
                s,q,_,_=check(v,[],nothing);b,bq=baseline
                @assert v.c.v==[7,4,17,0,0,11] && b[1]==s[1] && matmatch(b[2],s[2]) && b[3]==s[3] && q==bq
                rep>0 && println(io,join((rep,k,meter,m.time,m.bytes,v.h.time,nt[],nb[],phT[7],phB[7],phT[1],phB[1]),'\t'));flush(io)
            end
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__;testbuf();end
