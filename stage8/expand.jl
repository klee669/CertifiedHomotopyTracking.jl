import CertifiedHomotopyTracking as CH
using Symbolics, Nemo, LinearAlgebra, SHA
BLAS.set_num_threads(1)
const C = AcbField(256)
const tag = ARGS[1]
const id = parse(Int, ARGS[2])
const src = joinpath(@__DIR__,"snapshot","inputs",tag)
include(joinpath(src,"system.jl"))
const input = CH.PolynomialInput(sys)
const startpoint = include_string(Main,readlines(joinpath(src,"roots.txt"))[id])
const file = only(filter(x -> startswith(x, "$tag-$id-eager-"), readdir(joinpath(@__DIR__, "proofs"))))
const proof = read(joinpath(@__DIR__, "proofs", file))
@assert endswith(file, bytes2hex(sha256(proof))*".wit")
const dir="replay"
mkpath(dir)
@assert Threads.nthreads()==1
println((;tag,id,file,bits=precision(C),julia=VERSION))
flush(stdout)

# Unmodified replay from the preceding translation experiment.
module Flat
import CertifiedHomotopyTracking: PolynomialInput, _PathWitness, _coefficient_value,
    _endpoint_enclosure_x, evaluate_H, evaluate_Jac, evaluate_dt, get_mid_vec, get_mid,
    load_certificate
using Nemo, LinearAlgebra
include("flat_reference.jl")
end

function metric(io,k,method,phase,t)
    println(io,join((k,method,phase,t.time,t.bytes,t.gctime,t.compile_time),'\t'))
end

function probe(sys, curve, r, P, ring, vars, io, k)
    C, R = sys.CC, sys.RR
    n = length(r)
    v = first(vars)
    lift(q) = sum((Nemo.coeff(q,k)*v^k for k in 0:Nemo.degree(q)); init=zero(ring))
    x = [lift(curve.p[j])+vars[j+1] for j in 1:n]
    T = lift(curve.T)
    expansion = @timed CH.evaluate_H(sys, x, T)
    H = expansion.value
    grouped = @timed begin
    columns = Dict{NTuple{n,Int},Vector{Nemo.AcbPolyRingElem}}()
    column(beta) = get!(() -> [P() for _ in 1:n], columns, beta)
    # The identity term is present even if H has no matching monomial.
    for i in 1:n
        column(ntuple(j -> Int(i == j), n))
        f = ring(H[i])
        for (powers, c) in zip(Nemo.exponent_vectors(f), Nemo.coefficients(f))
            beta = ntuple(j -> powers[j+1], n)
            Nemo.setcoeff!(column(beta)[i], powers[1], c)
        end
    end
    columns
    end
    columns = grouped.value
    post = @timed score(columns, curve, r, P, C, R)
    if k>0
        for (method, phase, tm) in ((:flat,:expand,expansion),(:flat,:group,grouped),(:flat,:score,post))
            metric(io,k,method,phase,tm)
        end
        flush(io)
    end
    return columns, post.value, expansion.time, grouped.time, post.time
end

function score(columns, curve, r, P, C, R)
    n=length(r)
    total = [R(0) for _ in 1:n]
    for (beta, raw) in columns
        weight = prod(r[j]^beta[j] for j in 1:n)
        for i in 1:n
            identity_term = Int(beta[i] == 1 && sum(beta) == 1)
            f = P(identity_term) - sum(curve.A[i,j]*raw[j] for j in 1:n)
            total[i] += CH._replay_bound(f, C, R)*weight
        end
    end
    return maximum(Float64(total[i]/r[i], RoundUp) for i in 1:n)
end


function compare_columns(old,new,P,n)
    count=0
    exact=0
    for beta in union(keys(old),keys(new)), row in 1:n
        a = haskey(old,beta) ? old[beta][row] : P()
        b = haskey(new,beta) ? new[beta][row] : P()
        for j in 0:max(Nemo.degree(a),Nemo.degree(b))
            x,y=Nemo.coeff(a,j),Nemo.coeff(b,j)
            @assert Nemo.overlaps(x,y) (beta,row,j,x,y)
            exact+=isequal(x,y)
            count+=1
        end
    end
    count,exact
end

function fixture(s,w)
    P,v=Nemo.polynomial_ring(s.CC,"v";cached=false)
    n=length(startpoint)
    ring,vars=Nemo.polynomial_ring(s.CC,["v";["w$j" for j in 1:n]];cached=false)
    left=CH._replay_node(s,w.first)
    cases=map(w.tubes) do edge
        right=CH._replay_node(s,edge.right)
        curve=CH._replay_curve(s,v,left,right,edge.degree)
        left=right
        curve,s.RR.(edge.radii)
    end
    return P,ring,vars,cases
end

function audit(s,w,root)
    P,ring,vars,cases=fixture(s,w)
    n=length(startpoint)
    open(joinpath(root,"phases.tsv"),"w") do io
        println(io,"tube\tmethod\tphase\tseconds\tbytes\tgc_s\tcompile_s")
        # Warm the baseline on one tube before deciding if expansion dominates.
        probe(s,cases[1]...,P,ring,vars,io,0)
        GC.gc()
        old=map(eachindex(cases)) do k
            a=probe(s,cases[k]...,P,ring,vars,io,k)
            @assert isfinite(a[2]) && a[2]<1
            println((;k,q=a[2],H=a[3],group=a[4],score=a[5]));flush(stdout)
            a
        end
        share=sum(t[3] for t in old)/sum(t[3]+t[4]+t[5] for t in old)
        println((;share));flush(stdout)
        share>=0.50 || return false
        equations=CH._replay_equations(s,Val(n))
        CH._replay_columns(equations,cases[1][1],P,Val(n))
        GC.gc()
        prep=@timed CH._replay_equations(s,Val(n))
        metric(io,0,:horner,:equations,prep)
        open(joinpath(root,"scores.tsv"),"w") do f
            println(f,"tube\tflat_q\thorner_q\tcoefficients\texact_equal")
            for k in eachindex(cases)
                curve,r=cases[k]
                tm=@timed CH._replay_columns(prep.value,curve,P,Val(n))
                metric(io,k,:horner,:expand_group,tm)
                post=@timed score(tm.value,curve,r,P,s.CC,s.RR)
                metric(io,k,:horner,:score,post)
                @assert post.value<1 && isfinite(post.value)
                count,exact=compare_columns(old[k][1],tm.value,P,n)
                println(f,join((k,old[k][2],post.value,count,exact),'\t'))
                flush(f)
            end
        end
        true
    end
end

function trial(method,data,anchor)
    if method==:flat
        Flat.verify_certificate(input,anchor,IOBuffer(data))
    else
        CH.verify_certificate(input,anchor,IOBuffer(data))
    end
end

function negatives(w)
    narrow=deepcopy(w)
    narrow.tubes[1].radii[1]=nextfloat(0.)
    wide=deepcopy(w)
    wide.tubes[1].radii .= 1.0e6
    reordered=deepcopy(w)
    reordered.tubes[2]=reordered.tubes[1]
    for verify in (Flat.verify_certificate,CH.verify_certificate)
        @assert verify(input,startpoint,narrow).status==:containment_failed
        @assert verify(input,startpoint,wide).status==:bound_failed
        @assert verify(input,startpoint .+ 2,w).status==:start_mismatch
        @assert verify(input,startpoint,reordered).status==:time_order
    end
    println("NEGATIVE PASS")
end

function benchmark(w)
    # Warm both complete call graphs with the same truncated prefix.
    prefix=CH._PathWitness(w.mode,w.first,w.tubes[1:1])
    for f in (Flat.verify_certificate,CH.verify_certificate)
        @assert f(input,startpoint,prefix).status==:incomplete_path
    end
    # Warm IO + public API specializations, with full parsing but no tube work.
    for m in (:flat,:horner)
        @assert trial(m,proof,startpoint .+ 2).status==:start_mismatch
    end

    ref=nothing
    open(joinpath(dir,"wall.tsv"),"w") do io
        println(io,"round\tmethod\tseconds\tbytes\tgc_s\tcompile_s\ttubes\tlinks\tnodes\tmax_q")
        for k in 1:parse(Int,ARGS[3])
            for method in (isodd(k) ? (:flat,:horner) : (:horner,:flat))
                GC.gc()
                tm=@timed trial(method,proof,startpoint)
                q=tm.value
                @assert q.success && q.tubes==7 && q.links==6
                isnothing(ref) && (ref=q)
                @assert (q.nodes,q.status,q.failed_tube)==(ref.nodes,ref.status,ref.failed_tube)
                @assert all(isequal.(ref.endpoint_region,q.endpoint_region))
                println(io,join((k,method,tm.time,tm.bytes,tm.gctime,tm.compile_time,
                    q.tubes,q.links,q.nodes,q.max_q),'\t'))
                flush(io)
                println((;k,method,tm.time,tm.bytes,tm.compile_time,q.max_q));flush(stdout)
            end
        end
    end
    negatives(w)
    println("PASS ", file)
end

witness=CH.load_certificate(input,IOBuffer(proof))
if audit(input.system,witness,dir)
    benchmark(witness)
else
    println("NO BOTTLENECK")
end
