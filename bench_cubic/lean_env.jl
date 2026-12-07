using TOML
# Benchmark-only project: retain the locked strong dependency closure.
p = TOML.parsefile("Project.toml")
m = TOML.parsefile("Manifest.toml")
delete!(p["deps"], "GAP")
delete!(p["compat"], "GAP")
table = m["deps"]
filter!(!=("GAP"), only(table[p["name"]])["deps"])
queue = [p["name"]]
seen = Set{String}()
while !isempty(queue)
    name = pop!(queue)
    name in seen && continue
    push!(seen, name)
    for entry in table[name]
        deps = get(entry, "deps", [])
        append!(queue, deps isa Dict ? keys(deps) : deps)
    end
end
filter!(kv -> first(kv) in seen, table)
for (file, data) in [("Project.toml",p), ("Manifest.toml",m)]
    open(io -> TOML.print(io,data; sorted=true), file, "w")
end
