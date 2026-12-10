using CertifiedHomotopyTracking, Statistics
const CH=CertifiedHomotopyTracking
module EagerCharts
using CertifiedHomotopyTracking
using Symbolics
source=read(ENV["EAGER_SOURCE"],String)
include_string(@__MODULE__,first(split(source,"\n\"\"\"";limit=2)))
end
@variables x y z t u0
const vars=[u0,x,y,z]
const eqs=CH.homogenize_system([x^3+y*z-t, y^2+z*x-1,z^3-x^2+t*y],[x,y,z],u0)
const cc=AcbField(128)
const xx=[cc(2),cc(3),cc(4)]
function probe(fs,i)
    map(tab->tab[i](xx,cc(1)),fs)
end
function sample(f)
    before=time_ns()
    fs=f(eqs,vars,t,[])
    setup=time_ns()
    z=probe(fs,1)
    first=time_ns()
    for i=2:length(vars);probe(fs,i);end
    full=time_ns()
    for _=1:100;probe(fs,1);end
    last=time_ns()
    (setup-before,first-before,full-before,(last-full)/100).*1e-6
end
for (k,order) in enumerate(((:eager,:lazy),(:lazy,:eager),(:eager,:lazy),(:lazy,:eager),(:eager,:lazy)))
    for mode in order
        GC.gc()
        times=sample(mode==:lazy ? CH._compile_projective_charts : EagerCharts._compile_projective_charts)
        println("CHART ",k," ",mode," ",join(times," "))
    end
end
