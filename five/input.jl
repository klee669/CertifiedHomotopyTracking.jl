# Extract only the literal parameters, the approximate starts and the seeded draws.
# Julia 1.12.6 stdlib only: no tracking or polynomial package.
using Random
dir = joinpath(@__DIR__, "..", "walkthrough", "vision")
src = read(joinpath(dir, "five_point.jl"), String)
bp = Core.eval(@__MODULE__, Meta.parse(match(r"(?s)bp = (\[.*?\n\])", src)[1]))
starts = include(joinpath(dir, "data", "five_point_starts.jl"))
rng = MersenneTwister(1)
points = [[cis(2pi*rand(rng)) for _ in bp] for _ in 1:3]
@assert length(starts) == 20 && length(bp) == 20
for row in (bp, points..., starts...)
    println(join((string(real(z), " ", imag(z)) for z in row), " "))
end
