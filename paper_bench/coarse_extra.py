"""Compile a frozen case along its supplied parameter edge without decimal rounding."""
import json,sys
from pathlib import Path
import sympy as s
from inputs import expression

def prepare(f,d):
    data=json.loads(f.read_text());d.mkdir(parents=True,exist_ok=True)
    variables,pars=data["variables"],data["parameters"]
    ids=variables+pars
    def vec(z):
        return "["+",".join("C("+expression(v,[],True)+")" for v in z)+"]"
    eqs=[expression(e,ids) for e in data["system"]]
    a,b=data["path"]
    # Numeric division of literal integers in Julia must not go via Float64.
    def exact(v): return v.replace(" / "," // ")
    (d/"system.jl").write_text("@variables "+" ".join(ids+["unit_i"])+"\nvs=["+",".join(variables)+"]\nF=["+",\n".join(exact(e) for e in eqs)+"]\nsys=CH.make_edge_system(CH.compile_edge_homotopy(F,vs,["+",".join(pars)+"];const_vars=[unit_i]),"+exact(vec(a))+","+exact(vec(b))+",[C(0,1)])\n")
    (d/"roots.txt").write_text("\n".join(exact(vec(z)) for z in data["fiber"])+"\n")
    t=s.Dummy("progress"); xs=list(map(s.Symbol,variables)); local={v:s.Symbol(v) for v in ids}
    def parse(v):return s.sympify(v.replace("^","**"),locals=local,rational=True)
    sub={local[p]:parse(l)+(parse(r)-parse(l))*t for p,l,r in zip(pars,a,b)}
    with (d/"terms").open("w") as out:
        for i,eq in enumerate(data["system"],1):
            for exp,c in s.Poly(parse(eq).subs(sub),t,*xs).terms():
                re,im=c.as_real_imag()
                assert re.is_Rational and im.is_Rational
                print(i,*exp,re,im,file=out)
    print(d.name,len(data["fiber"]),flush=True)

if __name__=="__main__":prepare(*map(Path,sys.argv[1:]))
