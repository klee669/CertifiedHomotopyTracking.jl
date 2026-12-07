"""Build frozen inputs and reference files, without running any tracker."""
import hashlib, json, re, subprocess, sys
from pathlib import Path
import sympy as s

out=Path(__file__).resolve().parent/"cases"
dense, hom, ed=map(Path,sys.argv[1:])
def git(repo,rev,file):
    return subprocess.check_output(["git","-C",repo,"show",rev+":"+file]).decode()
def parse(v):
    return s.sympify(v.replace("^","**"),rational=True)
def katsura(k):
    xs=[f"x{i}" for i in range(k+1)]
    eq=[" + ".join([xs[0]]+["2*"+v for v in xs[1:]])+" - 1"]
    for m in range(k):
        eq.append("+".join(xs[abs(j)]+"*"+xs[abs(m-j)] for j in range(-k,k+1) if abs(m-j)<=k)+"-"+xs[m])
    start=[f"{(i+1)/8} + {(-1)**i/8}*I" for i in range(k+1)]
    point=dict(zip(map(s.Symbol,xs),map(parse,start)))
    def cfmt(q):
        a,b=q.expand().as_real_imag()
        assert s.Rational(float(a))==a and s.Rational(float(b))==b
        return f"({float(a)} + ({float(b)})*I)"
    polys=[f"({v}) - (1 - t)*{cfmt(parse(v).subs(point))}" for v in eq]
    return dict(variables=xs,system=polys,parameters=["t"],path=[["0"],["1"]],fiber=[start])
for tag in ["derived2","gl36","derived4","gl37","seed1-m3","seed1-m5","seed1-m7","seed4-m3","seed4-m5","katsura3","katsura5"]:
    d=out/tag; d.mkdir(parents=True,exist_ok=True)
    if tag.startswith("seed"):
        raw=(ed/(tag+".json")).read_text()
        a,b=re.fullmatch(r"seed(\d+)-m(\d+)",tag).groups()
        for rep in (1,2): (d/f"aff{rep}.log").write_bytes((ed/f"rust-{a}-{b}-{rep}.log").read_bytes())
        if tag!="seed4-m5":
            assert json.loads(raw)==json.loads(git(hom,"audit/hom",f"bench_cubic/inputs/{tag}.json"))
            for rep in (1,2,3): (d/f"hom{rep}.log").write_text(git(hom,"audit/hom",f"results/{tag}-{rep}.log"))
    elif tag.startswith("katsura"):
        raw=json.dumps(katsura(int(tag[-1])))
    else:
        raw=git(dense,"audit/dense",f"results/{tag}.json")
        for mode in ("aff","hom"):
            for rep in range(3): (d/f"{mode}{rep+1}.log").write_text(git(dense,"audit/dense",f"results/{tag}-{mode}-{rep}.log"))
    (d/"input.json").write_text(raw); data=json.loads(raw)
    t=s.Symbol("_progress"); xs=list(map(s.Symbol,data["variables"]))
    params=dict(zip(map(s.Symbol,data["parameters"]),[parse(a)+(parse(b)-parse(a))*t for a,b in zip(*data["path"])]))
    def ri(q):
        re,im=q.expand(complex=True).as_real_imag()
        assert re.is_Rational and im.is_Rational
        return str(re)+" "+str(im)
    with (d/"terms").open("w") as f:
        for i,eq in enumerate(data["system"],1):
            for exp,c in s.Poly(parse(eq).subs(params),t,*xs).terms():
                print(i,*exp,ri(c),file=f)
    assert len(data["fiber"])==1
    (d/"anchor").write_text("".join(ri(parse(z))+"\n" for z in data["fiber"][0]))
    print(tag,hashlib.sha256(raw.encode()).hexdigest()[:12])
