include("posteriori_cse_compare.jl")
const labels=(:jac,:hessian,:search,:tH,:tAF,:tAJ,:sH,:sAF,:piece_setup,:pieceH,:pieceAF,:sAJ,:s_inverse,:hess_to_L,:t_inverse,:s_enter)
const nsums=zeros(UInt64,length(labels))
const hits=zeros(Int,length(labels))
const mode=Ref(:time)
@inline begin_meter()=mode[]===:time ? time_ns() : UInt64(Base.gc_bytes())
@inline function finish_meter(i,s)
    nsums[i]+=begin_meter()-s
    hits[i]+=1
    nothing
end
struct ExtraMeter end
function measure(::ExtraMeter,i,f,args...;kw...)
    s=begin_meter();v=f(args...;kw...);finish_meter(i,s);v
end

# Install counters in this Julia process only. Pin source digests so spans
# cannot silently change after edits. Counters never wrap each other.
function instrument(file,digest,range,spans;returnline=0)
    path=joinpath(dirname(Base.active_project()),"src",file)
    @assert bytes2hex(sha256(read(path)))==digest
    lines=readlines(path); out=String[]
    for k in range
        for (a,b,i) in spans
            k==a && push!(out,"__stamp=Main.begin_meter()")
        end
        push!(out,k==returnline ? replace(lines[k],"return "=>"__result = ") : lines[k])
        for (a,b,i) in spans
            k==b && push!(out,"Main.finish_meter($i,__stamp)")
        end
        k==899 && returnline==898 && push!(out,"return __result")
    end
    Base.include_string(CHT,join(out,"\n"),path)
end
function install()
    p="bd60cec6078035866464ef0c6538a6b33923ee6ea28cbe1bf0faf5b25aaf124c"
    w="fa1633bcd4e485c716846b86713c5af82bf2a747b4d588f35f05473d8800fbfe"
    instrument("posteriori_certification.jl",p,835:889,[(842,843,15),(846,846,4),(848,848,5)])
    instrument("posteriori_certification.jl",p,895:900,[(898,899,6)];returnline=898)
    instrument("weighted_secant.jl",w,8:154,[(11,11,16),(33,34,13),(39,39,7),(44,46,8),
        (56,57,9),(58,58,10),(59,61,11),(65,71,12),(91,95,14)])
    instrument("weighted_secant.jl",w,182:200,[(193,193,14)])
end
function check(rows)
    counts=[length(r.leaves) for r in rows]
    @assert counts==[2,4,4,6,8,8,8,8,8,12,16,16,16,16,16,16,16,8,8,8,8,8,8,8,10,16,19,32,46,32,32,32,32,32,32,32,32,27,14]
    @assert all(r->all(r.links)&&all(last,r.leaves),rows)
    @assert maximum(v[3] for r in rows for v in r.leaves)==6
end
function measured_passes(sys,pts,base)
    for m in (:time,:alloc)
        mode[]=m
        replay(sys,pts[1:2],true,ExtraMeter())
        fill!(hits,0);fill!(nsums,0);GC.gc()
        t=@timed replay(sys,pts,true,ExtraMeter());check(t.value)
        @assert t.value==base
        println("TOTAL,",m,",",t.time,",",t.bytes,",",t.gctime)
        for i in eachindex(labels)
            println("PHASE,",m,",",labels[i],",",hits[i],",",nsums[i])
        end
        flush(stdout)
    end
end
function build_fixed_system()
    @variables x y z l a b d
    s=x^2+y^2; cc=AcbField(256);rng=MersenneTwister(4)
    sys=make_edge_system(compile_edge_homotopy([2*(x-a)-10*l*s^4*x,2*(y-b)-10*l*s^4*y,
        2*(z-d)+4*l*z^3,z^4-s^5],[x,y,z,l],[a,b,d]),cc.([-.25,0,1.5]),[cc(cis(2pi*rand(rng))) for _=1:3])
    sys
end
function fixed_points(sys)
    file=joinpath(@__DIR__,"posteriori_seed4_m5_points.csv")
    @assert bytes2hex(sha256(read(file)))=="cb6a008e345e8ae2f4e8a7d68566d6aa183b9bcb04963c54eb3095ddc29de8d1"
    cc=sys.CC
    pts=map(readlines(file)) do line
        fields=split(line,",");u,v=parse.(BigInt,split(fields[1],"//"));coords=parse.(Float64,fields[2:end])
        (;t=u//v,x=[cc(coords[i],coords[i+1]) for i=1:2:8])
    end
    @assert length(pts)==40 && pts[1].t==0 && pts[end].t==1
    pts
end
function fixed_inputs()
    BLAS.set_num_threads(1)
    sys=build_fixed_system()
    sys,fixed_points(sys)
end
function main_cost()
    sys,pts=fixed_inputs()
    replay(sys,pts[1:2],true,nothing);GC.gc()
    t=@timed replay(sys,pts,true,nothing);check(t.value)
    println("TOTAL,plain,",t.time,",",t.bytes,",",t.gctime);flush(stdout)
    install()
    Base.invokelatest(measured_passes,sys,pts,t.value)
end
abspath(PROGRAM_FILE)==(@__FILE__) && main_cost()
