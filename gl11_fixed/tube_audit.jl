function exactdump(z::ArbFieldElem)
    ptr=ccall((:arb_dump_str,Nemo.libflint),Ptr{UInt8},(Ref{ArbFieldElem},),z)
    try unsafe_string(ptr) finally ccall((:flint_free,Nemo.libflint),Cvoid,(Ptr{Cvoid},),ptr) end
end
function audit_tubes(result)
    open(ENV["TUBE_AUDIT"],"w") do io
        for e in result.attempts
            println(io,e.ok," ",e.a.t," ",e.b.t," ",e.g," ",e.k," ",join(bitstring.(e.r),","))
            e.ok || continue
            p=herm(e.a,e.b)
            for v in (e.a,e.inside...,e.b), j in eachindex(p)
                dist=up(abs(evaluate(p[j],C((v.t-e.a.t)/(e.b.t-e.a.t)))-v.x[j])+2R(v.radius))
                @assert dist<e.r[j]
                if hasproperty(e,:fl)
                    @assert dist<=e.fl[j]<e.r[j]
                end
            end
            for v in (e.a,e.b)
                println(io,v.t," ",bitstring(v.radius))
                for array in (v.x,v.v,v.A), z in array
                    println(io,exactdump(real(z))," ",exactdump(imag(z)))
                end
            end
        end
    end
end
