include("tail4_row_path.jl")
struct Budget <: Exception end
function sweep()
    BLAS.set_num_threads(1)
    @variables x y z l a b d
    cc=AcbField(53)
    start=cc.([1,0,1,.25]); v=[x,y,z,l]; p=[a,b,d]; s=x^2+y^2
    for m in (3,5,7)
        haskey(ENV,"ONLY_M") && m!=parse(Int,ENV["ONLY_M"]) && continue
        F=[2*(x-a)-2m*l*s^(m-1)*x,2*(y-b)-2m*l*s^(m-1)*y,2*(z-d)+4l*z^3,z^4-s^m]
        compiled=Reuse.compile_edge_homotopy(F,v,p)
        for line in eachline(joinpath(@__DIR__,"mac","targets.csv"))
            ss=split(line,",");seed=parse(Int,ss[1])
            haskey(ENV,"ONLY_SEED") && seed!=parse(Int,ENV["ONLY_SEED"]) && continue
            function rational(q)
                num,den=split(q,"/"); parse(BigInt,num)//parse(BigInt,den)
            end
            u=cc.(rational.(ss[2:end]))
            sys=Reuse.make_edge_system(compiled,cc.([1-m/4,0,1.5]),[u[i]+cc(0,1)*u[i+1] for i=1:2:6])
            ev=evaluator(Reuse,Val(:plain),nothing,tube_jacobian(sys),row_defect)
            hits=Ref(0);deadline=Ref(typemax(UInt64))
            function bounded(s,x,t,A,r,B,h,steps)
                hits[]+=1
                hits[]%32==0 && time_ns()>deadline[] && throw(Budget())
                ev(s,x,t,A,r,B,h,steps)
            end
            solve(stop)=Reuse.arb_direct(sys,start;stop,max_bits=85,evaluator=bounded)
            solve(1/128)
            for rep=1:2
                GC.gc();hits[]=0
                tic=time_ns();deadline[]=tic+parse(Int,get(ENV,"CASE_BUDGET","90"))*1_000_000_000
                res=try solve(1.) catch e; e isa Budget || rethrow(); nothing end
                sec=(time_ns()-tic)/1e9
                if isnothing(res)
                    println("CASE,$seed,$m,$rep,budget,$sec,0,$(hits[]),0");flush(stdout);break
                end
                println(join(("CASE",seed,m,rep,res.status,sec,res.accepted,res.builds,res.bits_used),","))
                if res.status===:success
                    println(join(("ROOT",seed,m,rep,[Float64(w) for z in res.rootbox for w in (real(z),imag(z))]...),","))
                end
                flush(stdout)
                res.status===:success || break
            end
        end
    end
end
sweep()
