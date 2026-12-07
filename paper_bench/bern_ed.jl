# Isotropic complex tubes in original ED coordinates. Remainder coefficient
# norms are bounded before preconditioning; center and linear terms retain v.
function edsystem(tag)
    m=parse(Int,split(tag,"-m")[2])
    path=joinpath(@__DIR__,"..","bench_cubic","inputs",tag*".json")
    vals=map(readlines(`python3 $(joinpath(@__DIR__,"..","bench_cubic","fixture.py")) $path`)) do l
        q=parse.(Rational{BigInt},split(l));[C(q[i],q[i+1]) for i=1:2:length(q)]
    end
    a,b,start=vals
    @variables x y z l u v w
    g=x^2+y^2
    F=[2*(x-u)-2m*l*g^(m-1)*x,2*(y-v)-2m*l*g^(m-1)*y,
       2*(z-w)+4l*z^3,z^4-g^m]
    make_edge_system(compile_edge_homotopy(F,[x,y,z,l],[u,v,w]),a,b),start,m
end
function edexpand(p,T,A,S,m)
    x,y,z,l=p
    a,b,c=[PR(s)+T*(e-s) for (s,e) in zip(S.p_start,S.p_end)]
    g=x^2+y^2; h=g^(m-1); k=g^(m-2)
    F=[2*(x-a)-2m*l*h*x,2*(y-b)-2m*l*h*y,2*(z-c)+4l*z^3,z^4-g^m]
    J=fill(PR(0),4,4)
    for i=1:2,j=1:2
        J[i,j]=(i==j ? 2-2m*l*h : PR(0))-4m*(m-1)*l*k*p[i]*p[j]
    end
    for i=1:2
        J[i,4]=-2m*h*p[i];J[4,i]=-2m*h*p[i]
    end
    J[3,3]=2+12l*z^2;J[3,4]=4z^3;J[4,3]=4z^3
    AF=[sum(A[i,j]*F[j] for j=1:4) for i=1:4]
    D=[PR(Int(i==j))-sum(A[i,k]*J[k,j] for k=1:4) for i=1:4,j=1:4]
    (;AF,D,p,A,m)
end
function edbounds(f,mode,bm)
    disk=mode==:rouche; norm=disk ? :abs : :one; m=f.m
    # For each homogeneous order h in w, coefficient below majorizes the
    # sum of monomial coefficient norms. Nonnegative polynomial products
    # give a rigorous, but not cancellation-aware, upper bound.
    X=[PR([C(controls(x,bm,norm)),C(1)]) for x in f.p]
    x,y,z,l=X;g=x^2+y^2
    H=[2m*l*g^(m-1)*x,2m*l*g^(m-1)*y,4l*z^3,z^4+g^m]
    W=[R(controls(f.A[i,j],bm,norm)) for i=1:4,j=1:4]
    map(1:4) do i
        y=controls(f.AF[i],bm,disk ? :abs : :y)
        z=up(sum(R(controls(f.D[i,j],bm,norm)) for j=1:4))
        tail=[up((disk ? 1 : k)*sum(W[i,j]*real(coeff(H[j],k)) for j=1:4)) for k=2:2m]
        (y,z,tail)
    end
end
