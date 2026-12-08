const ed_online=startswith(basename(only(ARGS)),"seed")
if ed_online
    include("heldout_policy.jl")
else
    include("dense36.jl")
end
function online_ed_edge(S,m,a,b)
    edge_degree(S,m,a,b,2).ok && return true,false
    p=herm(a,b);T=PR([C(a.t),C(b.t-a.t)]);fl=vec(maximum(bounds(p,a,b);dims=2))
    return rescue(S,m,a,b,p,T,fl)==:save,true
end
function shared_run(S,start,check)
    cert(t,x)=CH._certify_trace_node(S,(;t,x);node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
    h=Rational{BigInt}(0.1); a=cert(zero(h),start); @assert !isnothing(a) && all(abs.(a.x-start).<R(a.radius))
    acc=rej=rescue_tests=rescued=0
    while a.t<1
        if h<1//2^25 || acc+rej>=4096;return (false,acc,rej,rescue_tests,rescued,a);end
        h=min(h,1-a.t); t=a.t+h; v=C(t); b=nothing;ok=false
        try
            x=CH.get_mid_vec([a.x[i]+C(h)*a.v[i] for i in eachindex(start)])
            for _=1:12
                dx=CH.compute_preconditioner(S,x,v)*CH.evaluate_H(S,x,v)
                all(isfinite,dx) || break
                x=CH.get_mid_vec(AcbFieldElem[x[i]-dx[i] for i in eachindex(x)])
                maximum(up(abs(z)) for z in dx)<2.0^-44 && break
            end
            b=cert(t,x)
            if !isnothing(b) && length(b.v)==length(start)
                ok,used=check(a,b); rescue_tests+=used;rescued+=used && ok
            end
        catch e
            e isa DomainError || e isa DivideError || e isa LinearAlgebra.SingularException || rethrow()
        end
        if ok; a=b; acc+=1;h*=2
        else; rej+=1;h/=2;end
    end
    return true,acc,rej,rescue_tests,rescued,a
end
function measure(S,x,check)
    for rep=0:3
        GC.gc();m=@timed shared_run(S,x,check);ok,acc,rej,tr,sv,a=m.value
        println("SHARED ",join((rep,ok,acc,rej,tr,sv,m.time,m.bytes,Float64(a.t))," "))
        println("EP ",join([string(real(z)," ",imag(z)) for z in ComplexF64.(a.x)]," "))
        flush(stdout);ok || break
    end
end
if abspath(PROGRAM_FILE)!=@__FILE__
    nothing
elseif ed_online
    S,x,m=edsystem(basename(only(ARGS)));measure(S,x,(a,b)->online_ed_edge(S,m,a,b))
else
    measure(sys,start36,dense_edge)
end
