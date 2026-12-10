using TOML
# Identical dependency declarations on both sides; no dependency is downloaded.
root=only(ARGS)
for (file,key) in (("Project.toml","deps"),("Manifest.toml","deps"))
    p=joinpath(root,file)
    d=TOML.parsefile(p)
    if file=="Project.toml"
        d[key]["PrecompileTools"]="aea7be01-6a6a-4083-8856-8a6e6704d82a"
    else
        push!(only(d[key]["CertifiedHomotopyTracking"])["deps"],"PrecompileTools")
    end
    open(io->TOML.print(io,d;sorted=true),p,"w")
end
