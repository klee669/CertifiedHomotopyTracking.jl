include("../benchmark/row/tail4_row_path.jl")
include("register_kernel.jl")
for f in sort(readdir("results";join=true))
    endswith(f,".jl") && include(abspath(f))
end
using Symbolics

function problem(tag,cc)
    @variables x y z l a b d
    if startswith(tag,"seed")
        seed,m=parse.(Int,match(r"seed(\d+)-m(\d+)",tag).captures)
        q=x^2+y^2
        F=[2*(x-a)-2m*l*q^(m-1)*x,2*(y-b)-2m*l*q^(m-1)*y,2*(z-d)+4l*z^3,z^4-q^m]
        s=split(readlines(joinpath(@__DIR__,"../benchmark/row/mac/targets.csv"))[seed],',')
        @assert parse(Int,s[1])==seed
        vals=map(s[2:end]) do u
            a1,a2=parse.(BigInt,split(u,'/')); cc(a1//a2)
        end
        p0=cc.([1-m/4,0,1.5]); p1=[vals[i]+cc(0,1)*vals[i+1] for i=1:2:6]
        return Reuse.make_edge_system(Reuse.compile_edge_homotopy(F,[x,y,z,l],[a,b,d]),p0,p1),cc.([1,0,1,.25])
    elseif startswith(tag,"wilkinson")
        k=parse(Int,last(split(tag,'-')))
        F=[prod(x-j for j=1:20)+a*x^19]
        return Reuse.make_edge_system(Reuse.compile_edge_homotopy(F,[x],[a]),[cc(0)],[cc(0,2.0^-23)]),[cc(k)]
    else
        k=parse(Int,last(split(tag,'-')))
        F=[x^2+a*y-1,y^2+b*x-1]
        start=([1,1],[-1,1],[1,-1],[-1,-1])[k]
        return Reuse.make_edge_system(Reuse.compile_edge_homotopy(F,[x,y],[a,b]),cc.([0,0]),[cc(.5,.5),cc(.75,-.25)]),cc.(start)
    end
end

function solve(tag,jac)
    cc=AcbField(53);sys,x=problem(tag,cc)
    for (xx,t) in ((x,cc(0)),(cc.(1:length(x)),cc(.25)))
        @assert all(Nemo.overlaps.(cc.(Reuse.evaluate_Jac(sys,xx,t)),jac(xx,t)))
    end
    c=sys.compiled;sys.compiled=typeof(c)((i==2 ? jac : getfield(c,i) for i=1:fieldcount(typeof(c)))...)
    ev=evaluator(Reuse,Val(:plain),nothing,(s,x,t)->jac(x,t),row_defect)
    trialcount=Ref(0);observed=Ref(0)
    function counted(s,X,T,A,r,B,h,steps)
        ans=ev(s,X,T,A,r,B,h,steps)
        trialcount[]+=isnothing(ans) ? length(steps) : findfirst(==(ans.step),steps)
        ans
    end
    Reuse.arb_direct(sys,x;stop=1/128,max_bits=85,evaluator=counted)
    GC.gc();trialcount[]=0
    tm=@timed Reuse.arb_direct(sys,x;max_bits=85,evaluator=counted)
    v=tm.value
    println(join(("RESULT",tag,v.status,v.t,v.accepted,trialcount[]-v.accepted,v.builds,v.bits_used,tm.time),'\t'))
    if v.status==:success
        for (i,u) in enumerate(v.rootbox)
            println(join(("END",tag,i,Float64(real(u)),Float64(imag(u)),Float64(radius(real(u)),RoundUp),Float64(radius(imag(u)),RoundUp)),'\t'))
        end
    end
    flush(stdout)
end

BLAS.set_num_threads(1)
for tag in ARGS
    try
        solve(tag,getfield(Main,Symbol("jac_"*replace(tag,"-"=>"_"))))
    catch err
        err isa InterruptException && rethrow()
        println("ERROR\t",tag,"\t",sprint(showerror,err)); Base.show_backtrace(stdout,catch_backtrace()); println();flush(stdout)
    end
end
