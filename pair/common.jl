using CertifiedHomotopyTracking, Nemo, LinearAlgebra, Statistics
import CertifiedHomotopyTracking as CH
BLAS.set_num_threads(1)
const outdir = get(ENV,"PAIR_OUT","out")
mkpath(outdir)
const cc256 = AcbField(256)

function problem(n, d, rational)
    @variables t
    xs = [Symbolics.variable(Symbol("x",i)) for i in 1:n]
    e = d ÷ 2
    equations = map(1:n) do i
        y = xs[mod1(i+1,n)]
        z = 8n*(xs[i]^d-1)
        rational ? z/(3+y^e) - (i+1)*t : z - (i+1)*t*(3+y^e)
    end
    return equations,xs,t
end

function timedpost(M,plan,start)
    h = @timed M._tube_hc_trace(plan,start)
    c = @timed M.certify_posteriori(plan.input isa M.PolynomialInput ? plan : plan.input,start;
                                    trace=h.value)
    return (;result=c.value, seconds=h.time+c.time,hc=h.time,cert=c.time,
            bytes=h.bytes+c.bytes, certbytes=c.bytes,jit=h.compile_time+c.compile_time,
            gc=h.gctime+c.gctime, N=length(h.value.trace)-1)
end

function store(row)
    file = joinpath(outdir,"times.tsv")
    header = !isfile(file)
    open(file,"a") do io
        header && println(io,join(keys(row),'\t'))
        println(io,join(values(row),'\t'))
    end
end

function report(n,d,k,method,q,ok,status,b,trials,links,match,bits)
    store((;n,d,round=k,method,ok,status,b,trials,links,match,bits,q.N,q.seconds,q.hc,
           q.cert,q.bytes,q.certbytes,q.jit,q.gc,rss=Sys.maxrss()))
end

function eachcase(f)
    for n in parse.(Int,ARGS), d in (2,4,6)
        try
            println("Begin ",(n,d)); flush(stdout)
            Base.invokelatest(f,n,d)
        catch ex
            println("FAIL ",(n,d))
            showerror(stdout,ex,catch_backtrace()); println()
            open(joinpath(outdir,"failure.txt"),"a") do io
                println(io,(n,d),": ",sprint(showerror,ex))
            end
        end
        flush(stdout)
    end
end
