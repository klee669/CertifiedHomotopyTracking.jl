using Nemo, AbstractAlgebra, LinearAlgebra, Statistics
function part(path,a,b)
 include_string(Main,join(readlines(path)[a:b],"\n"),path)
end
part("src/internals/interval_arithmetic.jl",1,70)
part("src/internals/linear_algebra.jl",1,64)
p="experiments/paper_experiments/common/"
for f in ["higher_order_predictor","benchmark_systems"]
 include_string(Main,replace(read(p*f*".jl",String),"using CertifiedHomotopyTracking"=>""),f)
end
