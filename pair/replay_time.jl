using CertifiedHomotopyTracking, LinearAlgebra
import CertifiedHomotopyTracking as CH
BLAS.set_num_threads(1)
# Load only the previous independent replay routines, under private names.
old = read(`git show HEAD^:src/certificates/verify.jl`,String)
raw = old[findfirst("function _replay_columns",old).start:findfirst("\"\"\"\n    verify_certificate",old).start-1]
check = old[findfirst("function verify_certificate(input::PolynomialInput{N}",old).start:end]
Base.include_string(CH,replace(raw*check,"_replay_columns"=>"_old_columns",
    "_replay_score"=>"_old_score","verify_certificate"=>"_old_verify"))
path = abspath(joinpath(@__DIR__,"..","walkthrough","vision","five_point.jl"))
Base.include_string(Main,first(split(read(path,String),"vertices = ")),path)
function power_report(tag, ks)
    high = filter(>(1),ks)
    println(tag," entries=",length(ks)," high=",length(high)," distinct=",sort(unique(high)))
end
function exercise(plan, pt)
    input = plan.input
    power_report("first_shift",[row[3] for row in plan.first_shift])
    chart = CH._chart_terms(input,2)
    power_report("chart H",[row[2] for row in chart])
    power_report("chart J",[row[2] for row in chart for k in row[3] if k>0])
    power_report("chart dt",[row[2]-1 for row in chart if row[2]>0])
    equations = CH._replay_equations(input.system,Val(3))
    power_report("independent replay",[p[1] for eq in equations for p in Nemo.exponent_vectors(eq)])
    println("betas=",length(plan.betas)," node_rewrite=",plan.node_system !== input.system)
    result = certify_posteriori(plan,pt;max_depth=16)
    @assert result.success && all(result.links) && result.total_boxes==29
    io=IOBuffer()
    save_certificate(result,io)
    w=load_certificate(input,seekstart(io))
    before()=CH._old_verify(input,pt,w)
    after()=verify_certificate(input,pt,w)
    a,b=before(),after()
    println("before=",a.status," after=",b.status," tubes=",b.tubes," links=",b.links," q=",a.max_q," ",b.max_q)
    @assert isequal(a,b) && b.success && b.links==28
    for i in 1:4
        for (side, fn) in (isodd(i) ? (("old",before),("new",after)) : (("new",after),("old",before)))
            GC.gc()
            z=@timed fn()
            @assert isequal(z.value,b)
            println("TRIAL replay ",side," ",i," ",z.time," ",z.bytes," ",z.gctime," ",z.compile_time)
        end
    end
end
input=CircuitInput(make_edge_system(compiled,bp,first(points)))
pt=CH.get_mid_vec(CH._vertex_root(input.system,first(starts),0;seed=true))
exercise(prepare_certifier(input),pt)
