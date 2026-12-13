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

# Direct power-to-Bernstein transformation (no factorial convolution).
function original(f, C, R)
    n = Nemo.degree(f)
    n < 0 && return R(0)
    coeffs = [Nemo.coeff(f,k) for k in 0:n]
    upper = 0.0
    for j in 0:n
        b = coeffs[1]
        weight = C(1)
        for k in 1:j
            weight *= C(j-k+1)/C(n-k+1)
            b += coeffs[k+1]*weight
        end
        upper = max(upper, Float64(abs(b), RoundUp))
    end
    return R(upper)
end

struct Reuse
    weights::Dict{Int,Vector{Vector{AcbFieldElem}}}
end
Reuse() = Reuse(Dict{Int,Vector{Vector{AcbFieldElem}}}())
function (cache::Reuse)(f,C,R)
    n = Nemo.degree(f)
    n < 0 && return R(0)
    n > 48 && return original(f,C,R)
    table = get!(cache.weights,n) do
        map(0:n) do j
            w = C(1)
            row = AcbFieldElem[]
            for k in 1:j
                w *= C(j-k+1)/C(n-k+1)
                push!(row,w)
            end
            row
        end
    end
    coeffs = [Nemo.coeff(f,k) for k in 0:n]
    upper = 0.0
    tmp = C(0)
    for row in table
        b = deepcopy(first(coeffs))
        for k in eachindex(row)
            Nemo.mul!(tmp,coeffs[k+1],row[k])
            Nemo.add!(b,b,tmp)
        end
        upper = max(upper, Float64(abs(b),RoundUp))
    end
    R(upper)
end

function checksmall()
    for bits in (64,128,256)
        cc=AcbField(bits); rr=ArbField(bits)
        P,v=Nemo.polynomial_ring(cc,"v";cached=false)
        @assert iszero(CH._replay_bound(P(),cc,rr))
        for n in (0,1,2,9,32,73,301)
            # Highest Bernstein coefficient has a known modulus. Include
            # zero constants, cancellation, and an actual complex ball.
            for f in (v^n, (1-v)^n, (2v-1)^n, cc(0,1)*v^n,
                      cc(rr("1 +/- 0.01"),rr(0))*v^n)
                @assert Float64(CH._replay_bound(f,cc,rr),RoundUp) >= 1
            end
        end
        a=(1-v)^2+(1+cc(0,1))*v*(1-v)*2
        @assert Float64(CH._replay_bound(a,cc,rr),RoundUp) >= sqrt(2)
    end
end

function trial(bytes,method)
    method == :shift && return CH.verify_certificate(input,startpoint,IOBuffer(bytes))
    w=CH.load_certificate(input,IOBuffer(bytes))
    method == :old && return CH._verify_witness(input,startpoint,w,original)
    CH._verify_witness(input,startpoint,w,Reuse())
end
function diagnostic(bytes,ref)
    w=CH.load_certificate(input,IOBuffer(bytes))
    bad=deepcopy(w)
    bad.tubes[1].radii[1]=nextfloat(0.0)
    for b in (original,CH._replay_bound)
        @assert CH._verify_witness(input,startpoint,bad,b).status==:containment_failed
        @assert CH._verify_witness(input,2 .+ startpoint,w,b).status==:start_mismatch
        @assert CH._verify_witness(input,startpoint,CH._PathWitness(w.mode,w.first,w.tubes[1:end-1]),b).status==:incomplete_path
        wide=deepcopy(w)
        wide.tubes[1].radii .= 1.0e6
        @assert CH._verify_witness(input,startpoint,wide,b).status==:bound_failed
    end
    # Compare every outward-rounded column bound on the identical polynomial.
    calls=equal=0; largest=0.0; elapsed=UInt64(0)
    function compare(f,c,r)
        t0=time_ns()
        a=original(f,c,r)
        elapsed+=time_ns()-t0
        b=CH._replay_bound(f,c,r)
        calls+=1
        equal+=isequal(a,b)
        largest=max(largest,abs(Float64(a)-Float64(b))/max(Float64(a),floatmin()))
        a
    end
    q=CH._verify_witness(input,startpoint,w,compare)
    @assert q.max_q==ref.max_q && q.success
    println((;negative_tests=4,calls,equal,largest,bound_s=elapsed/1e9))
end
function runone(name,policy)
    bytes=read(joinpath(@__DIR__,"proofs",name))
    @assert endswith(name,bytes2hex(sha256(bytes))*".wit")
    methods=tag=="gl6" ? [:old,:shift] : [:old,:reuse,:shift]
    ref=nothing
    open("replay/$tag-$id-$policy.tsv","w") do io
        println(io,"round\torder\tmethod\tseconds\tbytes\tgc_s\tjit_s\ttubes\tlinks\tnodes\tmaxq\tpeak_bytes")
        for k in 0:parse(Int,ARGS[3])
            for (idx,m) in enumerate(iseven(k) ? methods : reverse(methods))
                GC.gc()
                t=@timed trial(bytes,m)
                q=t.value
                @assert q.success
                isnothing(ref) && (ref=q)
                @assert (q.tubes,q.links,q.nodes)==(ref.tubes,ref.links,ref.nodes)
                @assert all(isequal.(q.endpoint_region,ref.endpoint_region))
                m==:reuse && @assert q.max_q==ref.max_q
                println(io,join((k,idx,m,t.time,t.bytes,t.gctime,t.compile_time,q.tubes,q.links,q.nodes,q.max_q,Sys.maxrss()),'\t'))
                flush(io)
                println((;tag,id,policy,k,m,t.time,t.bytes,q.tubes,q.nodes,q.max_q))
                flush(stdout)
            end
        end
    end
    tag=="gl6" || diagnostic(bytes,ref)
    println("PASS ",name)
end
checksmall()
for policy in ARGS[4:end]
    file=only(filter(s->startswith(s,"$tag-$id-$policy-"),readdir(joinpath(@__DIR__,"proofs"))))
    runone(file,policy)
end
