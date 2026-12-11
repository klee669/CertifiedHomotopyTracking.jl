include("../benchmark/row/tail4_row_path.jl")
include("../bench_family/register_kernel.jl")
using Symbolics
for f in sort(readdir("results";join=true))
    endswith(f,".jl") && include(abspath(f))
end
save(fields...)=open(io->println(io,join(fields,'\t')),"results/timing.tsv","a")
function jsetup(make,jac)
    cc=AcbField(53);sys,x=make(cc)
    @assert all(iszero,Reuse.evaluate_H(sys,x,cc(0)))
    for (v,t) in ((x,cc(0)),(cc.(1:length(x)),cc(.5)))
        @assert all(Nemo.overlaps.(cc.(Reuse.evaluate_Jac(sys,v,t)),jac(v,t)))
    end
    c=sys.compiled
    sys.compiled=typeof(c)((i==2 ? jac : getfield(c,i) for i in 1:fieldcount(typeof(c)))...)
    ev=evaluator(Reuse,Val(:plain),nothing,(s,x,t)->jac(x,t),row_defect)
    ()->Reuse.arb_direct(sys,x;max_bits=85,evaluator=ev)
end
function compare(tag,make,jac)
    setup=@timed jsetup(make,jac);runj=setup.value;save("setup",tag,setup.time)
    function jr(rep)
        GC.gc()
        tm=@timed runj();v=tm.value
        save("julia",tag,rep,v.status,v.accepted,v.builds,v.bits_used,tm.time,tm.bytes,tm.gctime)
        if rep==0 && v.status==:success
            open("results/$(tag)-jl-end.txt","w") do io
                for z in v.rootbox
                    println(io,Float64(real(z))," ",Float64(imag(z))," ",Float64(radius(real(z)),RoundUp)," ",Float64(radius(imag(z)),RoundUp))
                end
            end
        end
        @assert v.status==:success && v.t==1
        v.accepted
    end
    function rr(rep)
        path="results/$(tag).json"
        ts=@timed read(`$(ENV["RUST_EXE"]) --jobs 1 --stats --arithmetic arb $path`,String)
        write("results/$(tag)-rust-$rep.log",ts.value)
        cap(p)=only(match(p,ts.value).captures)
        @assert cap(r"\"failures\":(\d+)")=="0"
        n=parse(Int,cap(r"\"steplist\":\[(\d+)\]"))
        save("rust",tag,rep,n,cap(r"\"maxpreclist\":\[(\d+)\]"),cap(r"\"time\":([.0-9eE+-]+)"),cap(r"\"overheadtime\":([.0-9eE+-]+)"),ts.time)
        n
    end
    nr=rr(0);nj=jr(0)
    for i=1:6
        if isodd(i); @assert jr(i)==nj; @assert rr(i)==nr
        else; @assert rr(i)==nr; @assert jr(i)==nj; end
    end
    println("finished ",tag," steps ",nj," / ",nr);flush(stdout)
end
BLAS.set_num_threads(1)
for tag in ARGS
    try
        compare(tag,getfield(Main,Symbol("problem_"*tag)),getfield(Main,Symbol("jac_"*tag)))
    catch err
        save("error",tag,sprint(showerror,err))
        showerror(stderr,err,catch_backtrace());println(stderr)
    end
end
