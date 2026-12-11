"""Prepare identical complete fibers and exact coefficient tables before timing."""
import itertools, json, math, os, shutil, subprocess, sys
from pathlib import Path
from fractions import Fraction as Q
sys.path[:0]=["bench_dense","bench_replay"]
from input import build
from translate import translate

base=Path("bench_bulk/inputs")
def setup(tag):
    p=Path("results")/tag
    p.mkdir(parents=True,exist_ok=True)
    if tag.startswith("dense"):
        n,d=map(int,tag[5:].split("d"))
        build(n,d,"-",five=True)
        doc=json.loads((p/"input.json").read_text())
        pool=["1","-1","0"] if d==3 else ["1","I","-1","( - I )"]
        doc["fiber"]=list(map(list,itertools.product(pool,repeat=n)))
        roots=["["+ ",".join("C("+x.replace("I","C(0,1)")+")" for x in v)+"]" for v in doc["fiber"]]
        with (p/"system.jl").open("a") as f: print("\nsys=first(make_system(C))",file=f)
    elif tag.startswith(("gl","seed")):
        doc=json.loads(((base if tag.startswith("gl") else Path("bench_family/inputs"))/(tag+".json")).read_text())
        for k in ("terms","system.jl"):shutil.copyfile(base/tag/k,p/k)
        roots=(base/tag/"roots.txt").read_text().splitlines()
    else:
        # Generate exact monomials for the verifier but preserve the factored
        # Wilkinson circuit for HC and the two direct engines.
        h={}
        def add(i,t,e,re,im=0):
            a,b=h.get((i,t,e),(0,0));h[i,t,e]=(a+re,b+im)
        if tag.startswith("wilk"):
            d=int(tag[4:]);vs=["x"];n=1
            pol=[1]
            for j in range(1,d+1):
                pol=[a-j*b for a,b in zip([0]+pol,pol+[0])]
            for j,c in enumerate(pol):add(1,0,(j,),c)
            add(1,1,(d-1,),0,Q(1,2**23))
            fact="*".join(f"(x - {j})" for j in range(1,d+1))
            eq=[fact+f" + t*(1/8388608)*I*x^{d-1}"]
            jr=[fact+f" + t*(1//8388608)*unit_i*x^{d-1}"]
            fiber=[[str(i)] for i in range(1,d+1)]
        else:
            k=int(tag[3:]);n=k+1;vs=[f"x{i}" for i in range(n)]
            def ex(*js):return tuple(js.count(i) for i in range(n))
            add(1,1,ex(),-1)
            for j in range(n):add(1,1,ex(j),1 if not j else 2)
            for a in range(k):
                for j in range(-k,k+1):
                    if abs(a-j)<=k:add(2+a,1,ex(abs(j),abs(a-j)),1)
                add(2+a,1,ex(a),-1)
            for j in range(n):
                for e,sg in [(ex(j) if j==0 else ex(j,j),1),(ex(),-1)]:
                    for t,s in [(0,sg),(1,-sg)]:add(j+1,t,e,s*Q(3,4),s)
            def render(i,julia):
                terms=[]
                for (row,t,e),(u,v) in h.items():
                    if row!=i or not(u or v):continue
                    def fq(q):return str(q).replace("/","//" if julia else "/")
                    c=f"({fq(u)} + ({fq(v)})*{'unit_i' if julia else 'I'})"
                    terms.append("*".join([c]+(["t"] if t else [])+[f"{x}^{b}" for x,b in zip(vs,e) if b]))
                return " + ".join(terms)
            eq=[render(i+1,False) for i in range(n)];jr=[render(i+1,True) for i in range(n)]
            fiber=[["1",*row] for row in itertools.product(["1","-1"],repeat=k)]
        with (p/"terms").open("w") as f:
            for (i,t,e),(a,b) in sorted(h.items()):
                if a or b:print(i,t,*e,a,b,file=f)
        doc=dict(system=eq,parameters=["t"],variables=vs,path=[["0"],["1"]],fiber=fiber)
        roots=["["+ ",".join(f"C({x})" for x in row)+"]" for row in fiber]
        (p/"system.jl").write_text("@variables "+" ".join(vs)+" t unit_i\nvs=["+",".join(vs)+"]\nF=["+",\n".join(jr)+"]\nsys=CH.make_edge_system(CH.compile_edge_homotopy(F,vs,[t];const_vars=[unit_i]),[C(0)],[C(1)],[C(0,1)])\n")
    assert len(roots)==len(doc["fiber"])==len(set(map(tuple,doc["fiber"])))
    assert all(len(a)==len(doc["variables"]) for a in doc["fiber"])
    (p/"roots.txt").write_text("\n".join(roots)+"\n")
    (p/"full.json").write_text(json.dumps(doc))
    return p,doc

def circuits(exe,p,doc):
    subprocess.run([exe,"--arithmetic","arb","--homogenize",str(p/"full.json")],
                   check=True,env=dict(os.environ,EXPORT_CHARTS=str(p.resolve())))
    vs=doc["variables"];parts=[]
    for i in range(len(vs)+1):
        var=vs if i==0 else ["__homogenization_variable__",*vs[:i-1],*vs[i:]]
        for op in ["j","f","dt"]:
            parts.append(translate(p/f"{op}-{i}.slp",var,f"bulk_{op}{i}",vector=op!="j"))
    for op in ["j","f","dt"]:
        parts.append("const compiled_"+op+"=Function["+ ",".join(f"bulk_{op}{i}" for i in range(1+len(vs)))+"]\n")
    (p/"charts.jl").write_text("\n".join(parts))
if __name__=="__main__":
    p,doc=setup(sys.argv[1])
    if len(sys.argv)>2:circuits(sys.argv[2],p,doc)
