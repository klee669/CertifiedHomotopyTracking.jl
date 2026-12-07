include("posteriori_L_reuse.jl")

mutable struct PrefixSample
    whole::Vector{Float64}
    prefixes::Matrix{Float64}
    ns::Vector{UInt64}
    Z::Matrix{Float64}
    base::Vector{Float64}
    cap::Float64
    rho::Float64
    rejected::Bool
end
const prefix_samples=PrefixSample[]

function observe_prefixes(src)
    function insert(s,a,b)
        @assert length(findall(a,s))==1
        replace(s,a=>b)
    end
    src=insert(src,"if residual_pieces>1","@assert residual_pieces==8; whole=copy(Y); pref=zeros(d,8); ns=zeros(UInt64,8)\n    if residual_pieces>1")
    src=insert(src,"V=piece(j,residual_pieces)","tic=time_ns(); V=piece(j,residual_pieces)")
    src=insert(src,"sub .= max.(sub,out)","sub .= max.(sub,out); ns[j+1]=time_ns()-tic; copyto!(view(pref,:,j+1),sub)")
    src=insert(src,"w=copy(base)","push!(Main.prefix_samples,Main.PrefixSample(whole,pref,ns,Z,base,cap,Float64(rho),false)); w=copy(base)")
    insert(src,"return skip(:linear_width_proposal)","last(Main.prefix_samples).rejected=true; return skip(:linear_width_proposal)")
end

function prefix_reject(s,j)
    Y=min.(s.whole,view(s.prefixes,:,j))
    w=copy(s.base)
    for _ in 1:6
        w=max.(w,(Y+s.Z*w)./s.rho)
        maximum(w)>s.cap && return true
    end
    false
end
function online_cost(samples)
    polls=0;hits=0
    for s in samples
        for j in 1:7
            polls+=1
            if prefix_reject(s,j)
                hits+=1
                break
            end
        end
    end
    (;polls,hits)
end
function run_prefix_audit(sys,pts)
    replay(sys,pts[1:2],true,nothing)
    empty!(prefix_samples);GC.gc()
    m=@timed replay(sys,pts,true,nothing);check(m.value)
    @assert length(prefix_samples)==5217
    hist=zeros(Int,9); saved=0; avoided=UInt64(0); total=UInt64(0)
    for s in prefix_samples
        flags=[prefix_reject(s,j) for j in 1:8]
        @assert issorted(flags) && last(flags)==s.rejected
        pos=something(findfirst(flags),9);hist[pos]+=1
        total+=sum(s.ns)
        if pos<8
            saved+=8-pos; avoided+=sum(view(s.ns,pos+1:8))
        end
    end
    online_cost(prefix_samples)
    costs=Float64[]
    for _ in 1:7
        GC.gc()
        tm=@timed online_cost(prefix_samples)
        @assert tm.value.hits==sum(hist[1:7])
        push!(costs,tm.time)
    end
    println((;hist,saved,avoided_seconds=avoided/1e9,total_piece_seconds=total/1e9,
        extra_seconds=costs,online_cost(prefix_samples)...,replay_seconds=m.time));flush(stdout)
    m.value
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
function wall_prefix(sys,pts,ref,early)
    replay(sys,pts[1:2],true,nothing);GC.gc()
    m=@timed replay(sys,pts,true,nothing)
    @assert isequal(ref,m.value)
    println((;early,seconds=m.time,bytes=m.bytes));flush(stdout)
end
function run_prefix()
    sys,pts=fixed_inputs()
    install_L(true,false;prefix_transform=observe_prefixes)
    ref=Base.invokelatest(run_prefix_audit,sys,pts)
    for early in (false,true,true,false)
        install_L(true,false;prefix_transform=early ? rearrange_checks : identity)
        Base.invokelatest(wall_prefix,sys,pts,ref,early)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run_prefix()
