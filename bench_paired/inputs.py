"""Use one exact input for both engines; dimensions and degrees come from its AST."""
import ast, itertools as it, json, random, subprocess, os, sys
from fractions import Fraction as Q
from pathlib import Path
sys.path.insert(0,"bench_replay")
from translate import translate
out=Path("results");out.mkdir(exist_ok=True)

def tree(s):return ast.parse(s.replace("^","**"),mode="eval").body
def emit(e,jl=False):
    if isinstance(e,ast.Name): return "unit_i" if jl and e.id=="I" else e.id
    if isinstance(e,ast.Constant):
        q=Q(str(e.value));return str(q.numerator) if q.denominator==1 else f"({q.numerator} {'//' if jl else '/'} {q.denominator})"
    if isinstance(e,ast.UnaryOp) and isinstance(e.op,ast.USub):return "( - "+emit(e.operand,jl)+" )"
    op={ast.Pow:"^",ast.Mult:"*",ast.Add:"+",ast.Sub:"-",ast.Div:("//" if jl else "/")}[type(e.op)]
    return f"({emit(e.left,jl)} {op} {emit(e.right,jl)})"
def degree(e,vs):
    if isinstance(e,ast.Name):return int(e.id in vs)
    if isinstance(e,ast.Constant):return 0
    if isinstance(e,ast.UnaryOp):return degree(e.operand,vs)
    a,b=degree(e.left,vs),degree(e.right,vs)
    if isinstance(e.op,ast.Pow):return a*e.right.value
    if isinstance(e.op,ast.Mult):return a+b
    if isinstance(e.op,ast.Div):assert b==0;return a
    return max(a,b)

def generated(tag,n,d):
    vs=[f"x{i}" for i in range(n)]
    start=["0"]*n
    if tag.startswith("broyden"):
        # Standard Broyden tridiagonal polynomial minus (1-t)F(0).
        eq=[f"(3 - 2*{x})*{x}"+(f" - {vs[i-1]}" if i else "")+(f" - 2*{vs[i+1]}" if i<n-1 else "")+" + t" for i,x in enumerate(vs)]
    else:
        rng=random.Random(36100+10*n+d)
        eq=[]
        for i in range(n):
            # All nonconstant monomials through degree d, with a diagonally dominant linear part.
            terms=[f"4*{vs[i]}"]
            for k in range(1,d+1):
                for ix in it.combinations_with_replacement(range(n),k):
                    coeff=rng.choice([-3,-2,-1,1,2,3]);terms.append(f"({coeff}/8)*"+"*".join(vs[j] for j in ix))
            terms.append(f" - t*({i+1}/4 + (1/8)*I)")
            eq.append(" + ".join(terms))
    return dict(variables=vs,parameters=["t"],system=eq,path=[["0"],["1"]],fiber=[start])

tags={"katsura3":None,"katsura5":None,"broyden4":(4,2),"broyden8":(8,2),"dense3d3":(3,3),"dense4d3":(4,3)}
for tag,cfg in tags.items():
    doc=json.loads(Path(f"bench_paired/fixtures/{tag}.json").read_text()) if cfg is None else generated(tag,*cfg)
    vs=doc["variables"];eq=list(map(tree,doc["system"]));start=list(map(tree,doc["fiber"][0]))
    assert len(eq)==len(start)==len(vs)
    doc["system"]=[emit(e) for e in eq];doc["fiber"]=[[emit(e) for e in start]]
    inp=out/(tag+".json");inp.write_text(json.dumps(doc))
    env=dict(os.environ,JAC_SLP=str((out/(tag+".slp")).resolve()),JAC_ONLY="1")
    subprocess.run([sys.argv[1],"--jobs","1","--arithmetic","arb",str(inp)],env=env,check=True)
    (out/(tag+"-jac.jl")).write_text(translate(out/(tag+".slp"),vs,"jac_"+tag))
    x=",".join(vs);f=",".join(emit(e,True) for e in eq)
    x0=",".join("cc("+emit(e,True).replace("unit_i","cc(0,1)")+")" for e in start)
    src=f"function problem_{tag}(cc)\n@variables {' '.join(vs)} t unit_i\nvs=[{x}]; F=[{f}]\nc=Reuse.compile_edge_homotopy(F,vs,[t];const_vars=[unit_i])\nReuse.make_edge_system(c,[cc(0)],[cc(1)],[cc(0,1)]),[{x0}]\nend\n"
    (out/(tag+"-sys.jl")).write_text(src)
    print(tag,len(vs),[degree(e,set(vs)) for e in eq],flush=True)
