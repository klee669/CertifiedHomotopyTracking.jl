"""Prepare reproducible fixtures from the three previously measured suites."""
import ast, itertools, json, shutil, sys
from fractions import Fraction as Q
from pathlib import Path

dst=Path(__file__).resolve().parent/"fixtures"
workspace=Path(sys.argv[1])

def expand(node,vs):
    # All coefficients in this earlier suite are small exactly representable dyadics.
    zero=(0,)*(len(vs)+1)
    if isinstance(node,ast.Constant):return {zero:complex(node.value)}
    if isinstance(node,ast.Name):
        if node.id=="I":return {zero:1j}
        i=["t",*vs].index(node.id)
        return {tuple(int(k==i) for k in range(len(zero))):1}
    if isinstance(node,ast.UnaryOp) and isinstance(node.op,ast.USub):
        return {e:-v for e,v in expand(node.operand,vs).items()}
    def product(a,b):
        out={}
        for e,x in a.items():
            for f,y in b.items():
                k=tuple(i+j for i,j in zip(e,f));out[k]=out.get(k,0)+x*y
        return out
    a,b=expand(node.left,vs),expand(node.right,vs)
    if isinstance(node.op,ast.Pow):
        out={zero:1}
        for _ in range(int(b[zero].real)):out=product(out,a)
        return out
    if isinstance(node.op,ast.Div):
        assert set(b)=={zero} and b[zero].imag==0
        return {e:x/b[zero] for e,x in a.items()}
    if isinstance(node.op,ast.Mult):return product(a,b)
    assert isinstance(node.op,(ast.Add,ast.Sub))
    s=1 if isinstance(node.op,ast.Add) else -1
    return {e:a.get(e,0)+s*b.get(e,0) for e in set(a)|set(b)}

for suite in ("paired_direct_dec12","dense_direct_post_dec12","bezout_five_dec12"):
    raw=workspace/suite/"raw"
    tags=("katsura3","katsura5","broyden4","broyden8","dense3d3","dense4d3") if suite.startswith("paired") else ("dense4d3","dense4d4","dense5d3","dense5d4")
    for tag in tags:
        dest=dst/(suite.split("_")[0]+"-"+tag);dest.mkdir(exist_ok=True)
        if suite.startswith("paired"):
            for kind,name,old,new in (("jac","jac","jac_"+tag,"orderedjac"),("sys","system","problem_"+tag,"make_system")):
                (dest/(name+".jl")).write_text((raw/f"{tag}-{kind}.jl").read_text().replace(old,new))
            doc=json.loads((raw/(tag+".json")).read_text())
            with (dest/"terms").open("w") as out:
                for row,eq in enumerate(doc["system"],1):
                    tab=expand(ast.parse(eq.replace("^","**"),mode="eval").body,doc["variables"])
                    for e,z in sorted(tab.items()):
                        if z:
                            assert e[0]<=1
                            print(row,*e,Q(z.real),Q(z.imag),file=out)
        else:
            for name in ("jac.jl","system.jl","terms"):
                shutil.copyfile(raw/tag/name,dest/name)
            if suite.startswith("bezout"):shutil.copyfile(raw/tag/"starts.tsv",dest/"starts.tsv")
