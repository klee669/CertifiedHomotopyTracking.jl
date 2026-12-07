import json, itertools, random, subprocess as sp, sys, statistics
from pathlib import Path
import sympy as sy
from decimal import Decimal,localcontext
from inputs import convert,readgit

tag=sys.argv[1]; n=6 if tag=="gl37" else 4
name="newton_dense-"+"-".join(["3"]*n)+"_all-paths_1"
data=readgit("/tmp/data","d30c9880c46d3b8b5486b0092570dc8d06a48e32","data/"+name+".json")
xs=sy.symbols(f"x0:{n}");t=sy.Symbol("t")
parse=lambda s:sy.sympify(s.replace("^","**"),rational=True)
def fmt(e):
    def dec(q):
        with localcontext() as ctx:
            ctx.prec=len(str(abs(q.p)))+len(str(q.q))+10
            v=format(Decimal(int(q.p))/Decimal(int(q.q)),"f")
            assert sy.Rational(v)==q
            return v
    terms=[]
    for a,c in sy.Poly(e,t,*xs).terms():
        re,im=c.as_real_imag()
        terms.append("*".join([f"({dec(re)} + ({dec(im)})*I)"]+[f"{v}^{k}" for v,k in zip((t,*xs),a) if k]))
    return " + ".join(terms)
assert data["path"]==[["0.0"],["1.0"]] and len(data["fiber"])==1
if tag.startswith("derived"):
    d=int(tag[-1]);rng=random.Random(3604);start=dict(zip(xs,map(parse,data["fiber"][0])))
    for i,eq in enumerate(data["system"]):
        f=sy.Poly(parse(eq).subs(t,1),*xs)
        terms=[(a,c) for a,c in f.terms() if sum(a)<=d]
        if d==4:
            for comb in itertools.combinations_with_replacement(range(n),4):
                a=tuple(comb.count(j) for j in range(n))
                terms.append((a,sy.Rational(rng.choice([-3,-2,-1,1,2,3]),8)+sy.I*sy.Rational(rng.randint(-3,3),8)))
        P=sum(c*sy.prod(x**k for x,k in zip(xs,a)) for a,c in terms)
        offset=sy.expand(P.subs(start))
        data["system"][i]=fmt(sy.expand(P+(t-1)*offset))
base=Path("/tmp")/tag;base.mkdir(exist_ok=True);convert(data,base)
with (base/"terms").open("w") as out:
    for i,eq in enumerate(data["system"],1):
        for exp,c in sy.Poly(parse(eq),t,*xs).terms():
            assert exp[0]<=1
            print(i,*exp,*[str(v) for v in c.as_real_imag()],file=out)
inp=Path("results")/(tag+".json");inp.write_text(json.dumps(data))
if len(sys.argv)>2 and sys.argv[2]=="prepare":
    (base/"anchor").write_text("".join(" ".join(map(str,parse(v).as_real_imag()))+"\n" for v in data["fiber"][0]))
    sys.exit(0)
for mode in ["aff","hom"]:
    for rep in range(3):
        log=sp.check_output(["dist/algpath","--jobs","1","--arithmetic","arb","--stats",*(["--homogenize"] if mode=="hom" else []),str(inp)],text=True)
        (Path("results")/f"{tag}-{mode}-{rep}.log").write_text(log)
sp.run(["julia","-t1","--project=.","paper_bench/dense36.jl",str(base)],check=True)
