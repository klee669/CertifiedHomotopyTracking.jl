"""Build the three front ends from a single list of dyadic monomials."""
import hashlib, itertools, json, math, os, subprocess, sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, "bench_replay")
from translate import translate

def coeff(i, ix):
    # Independent of the ambient degree and the number of variables.
    key = f"CHT-large-dense-v1:{i}:{ix}".encode()
    return Fraction((-3,-2,-1,1,2,3)[hashlib.sha256(key).digest()[0] % 6],8)

def form(z, julia):
    return f"({z.numerator}{'//' if julia else '/'}{z.denominator})"

def build(n, d, exe):
    tag = f"dense{n}d{d}"
    path = Path("results")/tag
    path.mkdir(parents=True, exist_ok=True)
    xs = [f"x{i}" for i in range(n)]
    eqs = [[], []]
    exact = []
    for i in range(n):
        rows = [[], []]
        for k in range(1,d+1):
            for ix in itertools.combinations_with_replacement(range(n), k):
                c = coeff(i,ix) + (3 if ix == (i,) else 0)
                e = [ix.count(j) for j in range(n)]
                mon = "*".join(xs[j]+(f"^{a}" if a>1 else "") for j,a in enumerate(e) if a)
                for jl,row in enumerate(rows):
                    row.append(form(c,jl)+"*"+mon)
                exact.append((i+1,0,e,c,Fraction(0)))
        u,v = Fraction(-(4+i),2), Fraction((-1)**i,2)
        exact.append((i+1,1,[0]*n,u,v))
        for jl,row in enumerate(rows):
            row.append("t*("+form(u,jl)+"+"+form(v,jl)+"*"+("unit_i" if jl else "I")+")")
            eqs[jl].append(" + ".join(row))
    p=path/"input.json"
    p.write_text(json.dumps(dict(system=eqs[0],variables=xs,parameters=["t"],path=[["0"],["1"]],fiber=[["0"]*n])))
    slp=path/"jac.slp"
    subprocess.run([exe,"--jobs","1","--arithmetic","arb",str(p)],env=dict(os.environ,JAC_SLP=str(slp.resolve()),JAC_ONLY="1"),check=True)
    (path/"jac.jl").write_text(translate(slp,xs,"orderedjac"))
    (path/"system.jl").write_text("function make_system(cc)\n@variables "+" ".join(xs)+" t unit_i\nvs=["+",".join(xs)+"]\nF=["+",\n".join(eqs[1])+"]\ncp=CH.compile_edge_homotopy(F,vs,[t];const_vars=[unit_i])\nCH.make_edge_system(cp,[cc(0)],[cc(1)],[cc(0,1)]),fill(cc(0),length(vs))\nend\n")
    with (path/"terms").open("w") as out:
        for i,t,e,c,q in exact:
            print(i,t,*e,c,q,file=out)
    assert len(exact)==n*math.comb(n+d,d)
    print(tag, n, d, len(exact),flush=True)

if __name__=="__main__":
    for n,d in [(4,3),(4,4),(5,3),(5,4)]:
        build(n,d,sys.argv[1])
