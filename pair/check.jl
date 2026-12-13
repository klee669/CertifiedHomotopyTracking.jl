include("rational.jl")
try
    include("reciprocal.jl")
catch err
    showerror(stdout,err,catch_backtrace());println()
    touch(joinpath(outdir,"failure.txt"))
end

function diagnostic()
    @variables x t
    for (f,x0) in [((x-t)/(2+x),0), ((x-1-t)/(2+x),1)]
        raw = compile_homotopy([f],[x],t)
        input = CircuitInput(raw,AcbField(128))
        for cap in (Inf,0.25)
            tr = collect_hc_trace(posteriori_hc_homotopy(input),ComplexF64[x0];
                                  t_start=0.0,t_target=1.0,max_step_size=cap)
            result = certify_posteriori(input,[x0];trace=tr)
            println((;x0,cap,tr.status,tr.success,tr.accepted_steps,tr.rejected_steps,
                    post_status=result.status, points=first(tr.trace,min(4,length(tr.trace)))))
        end
    end
end
try
    diagnostic()
catch err
    showerror(stdout,err,catch_backtrace());println()
    open(joinpath(outdir,"failure.txt"),"a") do io
        println(io,sprint(showerror,err))
    end
end

function check(n,d)
    d==6 && return
    equations,xs,t=problem(n,d,true)
    cp=compile_homotopy(equations,xs,t)
    input=CircuitInput(cp,cc256)
    start=ones(Int,n)
    post=certify_posteriori(input,start)
    @assert post.success
    base=CH.certified_region(post)
    for bits in (53,256)
        s=SpecializedHomotopy(cp,AcbField(bits))
        q=direct_path([s],s.CC.(start),false;rational=true)
        @assert q.ok
        face,r,_=q.endpoint
        # The earlier proof is valid for the whole terminal time slice
        # (not just the contracted enclosure). Include its moving center
        # uncertainty in this sufficient containment test.
        gap=CH.norm_inf(base-cc256.(face))
        delta=CH.norm_inf(cc256.(q.box)-CH.get_mid_vec(base))
        println((;n,d,bits,delta,gap,r,inclusion=gap<r));flush(stdout)
        open(joinpath(outdir,"endpoint.tsv"),"a") do io
            println(io,join((n,d,bits,post.counts.accepted,q.steps,delta,gap,r,gap<r),'\t'))
        end
        @assert gap < r
    end
end
eachcase(check)
