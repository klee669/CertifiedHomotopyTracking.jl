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

def bezout_inputs(path, n, d, xs, exact, eqs):
    # G_i=x_i^3-x_i or x_i^4-1. Both have d simple, exactly
    # representable roots, including in the 53-bit evaluators.
    pool={3:[(1,0),(-1,0),(0,0)],4:[(1,0),(0,1),(-1,0),(0,-1)]}[d]
    ids=sorted(sorted(range(d**n),key=lambda k:hashlib.sha256(f"bezout-five-v1:{n}:{d}:{k}".encode()).digest())[:5])
    roots=[[pool[(k//d**j)%d] for j in reversed(range(n))] for k in ids]
    assert len(set(map(tuple,roots)))==5
    field=lambda z: str(z[0]) if not z[1] else ("I" if z[1]==1 else "( - I )")
    printroots=[[field(z) for z in xs0] for xs0 in roots]
    with (path/"starts.tsv").open("w") as out:
        for idx,x in zip(ids,roots): print(idx+1,*[v for z in x for v in z],sep="\t",file=out)
    starts0=roots[0]
    # The previous target has t only on the constant forcing, evaluated here at 1.
    for f,rows in enumerate(eqs):
        gamma="(3//4 + unit_i)" if f else "(3/4 + I)"
        for i,x in enumerate(xs):
            target=rows[i].replace("t*(", "1*(")
            g=f"({x}^3 - {x})" if d==3 else f"({x}^4 - 1)"
            rows[i]=f"(1-t)*{gamma}*{g} + t*({target})"
    # Transverse-coefficient verifier reads a sparse polynomial in (t,x).
    # Keep one coefficient per key; repeated keys would be unsafe in readers
    # that assume collected monomials.
    h={}
    def add(key,a,b):
        u,v=h.get(key,(0,0));h[key]=(u+a,v+b)
    for i,_,e,c,q in exact: add((i,1,tuple(e)),c,q)
    for i in range(n):
        for degree,sign in [(d,1),(1 if d==3 else 0,-1)]:
            e=tuple(degree if j==i else 0 for j in range(n))
            for t,s in [(0,sign),(1,-sign)]:
                add((i+1,t,e),s*Fraction(3,4),s)
    expected={(i,tuple(e)):(c,q) for i,_,e,c,q in exact}
    from collections import defaultdict
    target=defaultdict(lambda:(0,0))
    for (i,t,e),(a,b) in h.items():
        u,v=target[i,e];target[i,e]=(u+a,v+b)
    assert {k:z for k,z in target.items() if any(z)}==expected
    return [(i,t,e,c,q) for (i,t,e),(c,q) in sorted(h.items()) if c or q],printroots,starts0

def build(n, d, exe, five=False):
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
    assert len(exact)==n*math.comb(n+d,d)
    starts=[["0"]*n];first=[(0,0)]*n
    if five: exact,starts,first=bezout_inputs(path,n,d,xs,exact,eqs)
    p=path/"input.json"
    doc=dict(system=eqs[0],variables=xs,parameters=["t"],path=[["0"],["1"]],fiber=starts[:1])
    p.write_text(json.dumps(doc))
    if five:
        for j,r in enumerate(starts,1):
            (path/f"input-{j}.json").write_text(json.dumps(dict(doc,fiber=[r])))
    slp=path/"jac.slp"
    if exe!="-":
        subprocess.run([exe,"--jobs","1","--arithmetic","arb",str(p)],env=dict(os.environ,JAC_SLP=str(slp.resolve()),JAC_ONLY="1"),check=True)
        (path/"jac.jl").write_text(translate(slp,xs,"orderedjac"))
    startvec="["+ ",".join(f"cc({a},{b})" for a,b in first)+"]"
    (path/"system.jl").write_text("function make_system(cc)\n@variables "+" ".join(xs)+" t unit_i\nvs=["+",".join(xs)+"]\nF=["+",\n".join(eqs[1])+"]\ncp=CH.compile_edge_homotopy(F,vs,[t];const_vars=[unit_i])\nCH.make_edge_system(cp,[cc(0)],[cc(1)],[cc(0,1)]),"+startvec+"\nend\n")
    with (path/"terms").open("w") as out:
        for i,t,e,c,q in exact:
            print(i,t,*e,c,q,file=out)
    print(tag, n, d, len(exact),flush=True)

if __name__=="__main__":
    for n,d in [(4,3),(4,4),(5,3),(5,4)]:
        build(n,d,sys.argv[1],five="--five" in sys.argv)
