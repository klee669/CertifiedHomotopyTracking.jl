include("load.jl")
part("src/internals/moore_box.jl",23,47)
part("src/internals/krawczyk.jl",70,112)
part("src/internals/predictors.jl",1,78)
part("src/internals/tracking_modules.jl",1,254)
part("src/homotopy.jl",111,120)
# Observe the existing loop counter before starting another step, only for adaptive.
sourcefile="src/tracking.jl"
lines=readlines(sourcefile)
@assert strip(lines[28])=="yield()"
lines[28]="iter == 50000 && return (nothing,iter); yield()"
include_string(Main,join(lines[15:156],"\n"),sourcefile)
