# Run with the seed4-native-comparison checkout as the active Julia project.
include("tail4_compare.jl")
using Symbolics

function tube_jacobian(sys)
    src=sys.source
    @assert src.kind===:edge && !src.projective && isempty(src.const_vars)
    n=length(src.parameters)
    @variables t_var p_starts[1:n] p_ends[1:n]
    paths=Dict(src.parameters[i]=>((1-t_var)*p_starts[i]+t_var*p_ends[i]) for i=1:n)
    eqs=[Symbolics.substitute(f,paths) for f in src.equations]
    j=Symbolics.jacobian(eqs,src.variables)
    raw=Symbolics.build_function(j,src.variables,t_var,p_starts...,p_ends...;
                                 expression=Val{false},cse=true)[1]
    (s,x,t)->raw(x,t,s.p_start...,s.p_end...,s.p_const...)
end

function run_cse_path()
    BLAS.set_num_threads(1)
    sys=Reuse.arb_surface(53)
    start=sys.CC.([1,0,1,.25])
    evs=[evaluator(Reuse,Val(:plain),nothing,jac) for jac in (Reuse.evaluate_Jac,tube_jacobian(sys))]
    solve(ev,stop)=Reuse.arb_direct(sys,start;stop,max_bits=85,evaluator=ev)
    for ev in evs
        @assert solve(ev,1/128).status===:success
    end
    for order in ((1,2),(2,1))
        roots=map(order) do i
            GC.gc()
            timed=@timed solve(evs[i],1.)
            res=timed.value
            println((;variant=i==1 ? :baseline : :cse,seconds=timed.time,gc=timed.gctime,
                     res.status,res.t,res.accepted,res.builds,res.bits_used,res.raises))
            flush(stdout)
            @assert res.status===:success && res.t==1
            i==1 && (@assert res.accepted==20670 && res.bits_used==69)
            res.rootbox
        end
        @assert length(roots[1])==length(roots[2])==4
        matched=Nemo.overlaps.(roots...)
        println((;endpoint_overlap=matched))
        flush(stdout)
        @assert all(matched)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run_cse_path()
