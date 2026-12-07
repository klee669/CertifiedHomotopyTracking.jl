include("heldout_policy.jl")
function missing_ed()
    tag="seed4-m5"; S,x,m=edsystem(tag); pts=fixedpoints(S,x,tag)
    @assert length(pts)==40 && first(pts).t==0 && last(pts).t==1
    for rep=0:3
        GC.gc(); r=path(S,m,pts,true)
        println("RUN ",tag," ",rep," true ",r.ms," ",join(r.row," "))
        println("EP ",join([string(real(z)," ",imag(z)) for z in ComplexF64.(CH.get_mid_vec(r.ep))]," "))
        flush(stdout)
    end
end
missing_ed()
