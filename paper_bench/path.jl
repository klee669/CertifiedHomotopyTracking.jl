using CertifiedHomotopyTracking
using LinearAlgebra
const CH = CertifiedHomotopyTracking
const C = AcbField(256)
BLAS.set_num_threads(1)
dir, mode, budget = ARGS
println("PHASE system"); flush(stdout)
prep = @elapsed include(joinpath(abspath(dir),"system.jl"))
xs = [Core.eval(Main,Meta.parse(line)) for line in eachline(joinpath(dir,"roots.txt"))]
println("PREP ",prep," roots ",length(xs)); flush(stdout)
function path(x, mode)
    mode == "track" && return track_path(sys,x)
    return certify_posteriori(sys,x;local_parameter_method=:cubic,
               threading=mode=="post2",ntasks=mode=="post2" ? 2 : 1)
end
function invoke(x,mode,i,phase)
    CH.GL_J[]=0; CH.GL_TM[]=0
    tic=time_ns()
    try
        res=path(x,mode)
        elapsed=(time_ns()-tic)*1e-9
        ok=res.success
        count=mode=="track" ? res.accepted_steps : res.total_boxes
        reject=mode=="track" ? res.rejected_steps : -1
        ep=ok ? (mode=="track" ? res.root : certified_region(res)) : []
        println("ROW\t",join((phase,i,ok,elapsed,count,reject,CH.GL_J[],CH.GL_TM[],join(string.(CH.convert_to_double_int.(ep)), ";")),"\t"))
    catch e
        println("ERROR\t",phase,"\t",i,"\t",sprint(showerror,e)[1:min(end,800)])
        i==1 && Base.show_backtrace(stdout,catch_backtrace())
        println()
    end
    flush(stdout)
end
function runall()
    if budget == "resume"
        ids=parse.(Int,readlines(joinpath(dir,"pending.txt")))
        isempty(ids) && return
        # Charge the compiler to the cold pass only; do not discard its outcome.
        invoke(xs[first(ids)],mode,first(ids),"cold")
        println("SYNC");flush(stdout);readline()
        for i in ids
            println("BEGIN ",i); flush(stdout)
            invoke(xs[i],mode,i,"measured")
            println("SYNC");flush(stdout);readline()
        end
        return
    end
    println("PHASE warm"); flush(stdout)
    invoke(first(xs),mode,1,"warm")
    println("PHASE measured"); flush(stdout)
    tic=time()
    n=0
    for (i,x) in enumerate(xs)
        time()-tic > parse(Float64,budget) && break
        println("BEGIN ",i); flush(stdout)
        invoke(x,mode,i,"measured")
        n=i
    end
    CH.GL_COUNT[]=true
    for i in 1:n
        time()-tic > 1.55*parse(Float64,budget) && break
        invoke(xs[i],mode,i,"count")
    end
end
runall()
