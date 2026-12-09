include("node101.jl")
using Statistics
const phase101=Ref(false)
const phT=zeros(8);const phB=zeros(Int,8);const phN=zeros(Int,8)
macro cost101(i,expr)
    esc(quote
        if phase101[]
            local measurement=@timed $expr
            phT[$i]+=measurement.time;phB[$i]+=measurement.bytes;phN[$i]+=1
            measurement.value
        else
            $expr
        end
    end)
end
# Preserve the original arithmetic while measuring disjoint major stages.
txt=read(joinpath(@__DIR__,"unified.jl"),String)
start=first(findfirst("function united(",txt))
stop=first(findnext("# Use the same coarsening",txt,start))
body=txt[start:prevind(txt,stop)]
for (orig,repl) in [
    "function united("=>"function measured_united(",
    "cachedshift(p,T,path_plan[])"=>"(@cost101 1 cachedshift(p,T,path_plan[]))",
    "mh1(h)"=>"(@cost101 2 mh1(h))",
    "U=[sum"=>"U=@cost101 3 [sum",
    "A=make_degree(sys,p,T,a,b,g)"=>"A=@cost101 4 make_degree(sys,p,T,a,b,g)",
    "test=chooser(sm,fl)"=>"test=@cost101 5 chooser(sm,fl)",
    "hi=chooser((y,d,BETA[ku],K[:,ku]),fl)"=>"hi=@cost101 5 chooser((y,d,BETA[ku],K[:,ku]),fl)",
    "coeffs(s)=signedcoef(raw(s),BETA[s],A)"=>"coeffs(s)=(@cost101 6 signedcoef(raw(s),BETA[s],A))"]
    global body
    @assert occursin(orig,body);body=replace(body,orig=>repl)
end
include_string(Main,body)
include_string(Main,replace(srcU,"ok,_=dense_edge(a,b,r)"=>"ok,_=measured_united(a,b,interior,r)","function certify_interval("=>"function inner101("))
function certify_interval(a,b,i,c)
    @cost101 7 inner101(a,b,i,c)
end
function samples101()
    sel[]=1; instrument[]=true;phase101[]=true
    open("results/stages.tsv","w") do f
        println(f,"rep\tstage\tcalls\ttime\tbytes")
        for rep=0:5
            GC.gc();nb[]=0;nt[]=0;fill!(phT,0);fill!(phB,0);fill!(phN,0)
            m=@timed execute(true,nothing,101);v=m.value
            check(v,[],nothing);@assert v.c.v==[7,4,17,0,0,11]
            rep==0 && continue
            for (j,k) in enumerate(("shift","bern","U","A","chooser","coeffs","tube"))
                println(f,join((rep,k,phN[j],phT[j],phB[j]),'\t'))
            end
            for (k,s,b) in (("node",nt[],nb[]),("hc",v.h.time,v.h.bytes),("total",m.time,m.bytes))
                println(f,join((rep,k,0,s,b),'\t'))
            end
            flush(f)
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__;samples101();end
