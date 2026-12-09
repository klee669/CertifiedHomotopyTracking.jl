import cmath,itertools,json,math,random,sys
import re
from pathlib import Path
sys.path.insert(0,"paper_bench")
from gl26_inputs import terms
from inputs import convert
tag=sys.argv[1];dest=Path("mid")/tag;dest.mkdir(parents=True,exist_ok=True)
if tag=="gl10":
    data=json.loads(Path("gl11_fixed/gl10-orig.json").read_text())
else:
    assert tag=="mix1216"
    rng=random.Random(12162026)
    eqs=[]
    for row,deg in enumerate((12,16)):
        terms0=[]
        for a in range(deg+1):
            for b in range(deg-a+1):
                c,d=[rng.randrange(-512,513)/256 for _ in range(2)]
                # Eight decimal digits exactly represent these multiples of 1/256.
                coef=f"({c:.8f}{d:+.8f}*I)"
                factors=[coef,"t"]+[f"x{j}^{k}" for j,k in enumerate((a,b)) if k]
                terms0.append("*".join(factors))
        gamma=(("0.75","0.625"),("-0.625","0.875"))[row]
        g=f"({gamma[0]}+{gamma[1]}*I)"; x=f"x{row}^{deg}"
        eqs.append(f"{g}*{x} - {g} - {g}*t*{x} + {g}*t + "+" + ".join(terms0))
    def point(i,d):
        z=cmath.exp(2j*math.pi*i/d);return f"{z.real:.17f} {'+' if z.imag>=0 else '-'} {abs(z.imag):.17f}*I"
    data=dict(system=eqs,variables=["x0","x1"],parameters=["t"],path=[["0.0"],["1.0"]],
              fiber=[[point(i,12),point(j,16)] for i,j in itertools.product(range(12),range(16))])
if tag=="mix1216":
    spaced=[re.sub(r"(?<=\d)([+-])(?=\d)",r" \1 ",eq) for eq in data["system"]]
    assert all(terms(x,2)==terms(y,2) for x,y in zip(data["system"],spaced))
    data["system"]=spaced
convert(data,dest);(dest/"input.json").write_text(json.dumps(data))
with (dest/"terms").open("w") as out:
    for k,eq in enumerate(data["system"],1):
        for e,(a,b) in terms(eq,2).items():
            if a or b:print(k,*e,a,b,file=out)
if tag=="gl10":
    for n in ("terms","roots.txt","system.jl"):
        assert (dest/n).read_bytes()==(Path("coarse_inputs/gl10")/n).read_bytes(),n
