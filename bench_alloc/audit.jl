mutable struct CrossCheck
    scratch::CH._JacStorage
    count::Int
    h::Int
    dt::Int
end
function check_values(sys,x,t,check,plain,scratch)
    before = deepcopy((x,t))
    direct = sys.CC.(plain(sys,x,t))
    compiled = sys.CC.(scratch(sys,x,t,check.scratch))
    @assert isequal((x,t),before) && !any(z -> any(y -> z === y,check.scratch.slots),compiled)
    @assert size(direct)==size(compiled) && all(isequal.(direct,compiled))
    return compiled
end
function CH._replay_H(sys,x,t,check::CrossCheck)
    check.h += 1
    return check_values(sys,x,t,check,CH.evaluate_H,CH._replay_H)
end
function CH._replay_dt(sys,x,t,check::CrossCheck)
    check.dt += 1
    return check_values(sys,x,t,check,CH.evaluate_dt,CH._replay_dt)
end
function CH._replay_jacobian(sys,x,t,check::CrossCheck)
    before = deepcopy(x)
    direct = CH.evaluate_Jac(sys,x,t)
    compiled = CH._replay_jacobian(sys,x,t,check.scratch)
    @assert all(isequal.(x,before))
    @assert size(direct) == size(compiled) && all(isequal.(direct,compiled))
    check.count += 1
    return compiled
end

function scores(M,input,w,opts...)
    sys = input.system
    P,v = Nemo.polynomial_ring(sys.CC, "v"; cached=false)
    equations = M._replay_equations(sys,Val(5))
    work = M._ReplayScratch(P,sys.CC,sys.RR)
    a = M._replay_node(sys,w.first,opts...)
    ans = Float64[]
    for e in w.tubes
        b = M._replay_node(sys,e.right,opts...)
        curve = M._replay_curve(sys,v,a,b,e.degree,opts...)
        q = M._replay_score(sys,curve,sys.RR.(e.radii),P,equations,work,e.extra_columns)
        push!(ans,q)
        a = b
    end
    return ans
end

function include_audit(input)
    open("out/audit.tsv","w") do io
        println(io,"id\ttube\tdegree\thints\told_q\tnew_q")
        for i in ids
            w = CH.load_certificate(input,filename(i))
            check = CrossCheck(CH._jac_storage(input),0,0,0)
            a,b = scores(Original,input,w,Original._jac_storage(input)),scores(CH,input,w,check)
            @assert check.h == check.dt == length(a)+1
            println("NODES ",i," H=",check.h," dt=",check.dt)
            @assert check.count == 2*(length(a)+1)+sum(e.degree-1 for e in w.tubes)
            println("JAC ",i," ",check.count," slots=",check.scratch.used,
                    " const=",length(check.scratch.constants)," powers=",length(check.scratch.powers))
            @assert isequal(a,b) && maximum(b) < 1
            for j in eachindex(a)
                e = w.tubes[j]
                println(io,join((i,j,e.degree,length(e.extra_columns),a[j],b[j]),'\t'))
            end
            for kind in (:small,:large,:start)
                bad = CH.load_certificate(input,filename(i))
                k = length(bad.tubes)
                x = startpoint(i)
                kind === :small && (bad.tubes[k].radii[1] = 1e-30)
                kind === :large && (bad.tubes[k].radii .= 1e3)
                kind === :start && (x[1] = -x[1])
                old = Original.verify_certificate(input,x,bad)
                new = CH.verify_certificate(input,x,bad)
                @assert isequal(old,new) && !new.success && isempty(new.endpoint_region)
                println("CONTROL ",i," ",kind," ",new.status," ",new.failed_tube)
            end
        end
    end
end
