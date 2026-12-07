using Nemo
function bench(p)
    C=AcbField(p); R=ArbField(p); e=R()
    ccall((:arb_add_error_2exp_si,Nemo.libflint),Cvoid,(Ref{ArbFieldElem},Int),e,-40)
    a=C(1.25,-0.75)+C(e,e); b=C(-0.5,1.125)+C(e,e); z=C()
    for rep in 0:7
        elapsed=@elapsed for i in 1:200000
            Nemo.mul!(z,a,b)
        end
        println("KERNEL nemo ",p," ",rep," ",elapsed*1e9/200000," ",z)
    end
end
println("FLINT ",unsafe_string(cglobal((:flint_version,Nemo.libflint),UInt8)))
foreach(bench,(53,128,256))
