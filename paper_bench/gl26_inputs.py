import io, json, re, sys, tokenize
from fractions import Fraction
from math import prod as product
from pathlib import Path
from inputs import convert, readgit

REV="d30c9880c46d3b8b5486b0092570dc8d06a48e32"
ROWS=[i for i in range(1,27) if i not in (14,19,20,23)]

def terms(eq,n):
    # Input polynomials are distributed; only scalar coefficients have parentheses.
    # Tokenize into top-level signed terms without splitting scientific notation.
    s=eq.strip().replace(" ","")
    pos=0; depth=0; chunks=[]
    for i,c in enumerate(s):
        if i and not depth and c in "+-" and s[i-1] not in "Ee":
            chunks.append(s[pos:i]);pos=i
        depth+=(c=="(")-(c==")")
    assert depth==0
    chunks.append(s[pos:])
    tab={}
    for term in chunks:
        sign=-1 if term.startswith("-") else 1
        term=term.lstrip("+-")
        expo=[0]*(n+1); coef=[Fraction(sign),Fraction(0)]
        for f in re.findall(r"\([^()]+\)|[^*()]+",term):
            m=re.fullmatch(r"(t|x(\d+))(?:\^(\d+))?",f)
            if m:
                j=0 if m[1]=="t" else int(m[2])+1
                expo[j]+=int(m[3] or 1);continue
            if f=="I": coef=[-coef[1],coef[0]];continue
            q=f.strip("()")
            pieces=re.findall(r"([+-]?)(\d+(?:\.\d*)?(?:[Ee][+-]?\d+)?)(\*I)?",q)
            assert "".join("".join(v) for v in pieces)==q,(q,term)
            ar=sum(Fraction(sg+v) for sg,v,im in pieces if not im)
            ai=sum(Fraction(sg+v) for sg,v,im in pieces if im)
            u,v=coef;coef=[u*ar-v*ai,u*ai+v*ar]
        assert expo[0]<=1
        key=tuple(expo); u,v=tab.get(key,(0,0));tab[key]=(u+coef[0],v+coef[1])
    return tab

def prepare(repo,i,d):
    ns=readgit(repo,REV,"tables/all/entries.json")["data_list"]
    data=readgit(repo,REV,"data/"+ns[i-1]+".json")
    assert data["path"]==[["0.0"],["1.0"]]
    d.mkdir(exist_ok=True,parents=True);convert(data,d)
    (d/"input.json").write_text(json.dumps(data))
    with (d/"terms").open("w") as out:
        for k,eq in enumerate(data["system"],1):
            tab=terms(eq,len(data["variables"]))
            # Independent polynomial fingerprints in F_65537 (256^2 = -1).
            mod=65537
            residue=lambda q:q.numerator*pow(q.denominator,-1,mod)%mod
            toks=[]
            for tok in tokenize.generate_tokens(io.StringIO(eq.strip()).readline):
                v=tok.string
                if tok.type==tokenize.NUMBER: v=str(residue(Fraction(v)))
                elif tok.type==tokenize.OP and v=="^": v="**"
                toks.append(v)
            # convert() above already validated the token whitelist.
            code=compile(" ".join(toks).strip(),"<input>","eval")
            for t in (0,1):
                xs=[2+(j*7+t)%23 for j in range(len(data["variables"]))]
                expected=eval(code,{"__builtins__":{}},dict(zip(data["variables"],xs),I=256,t=t))%mod
                got=sum((residue(cr)+256*residue(ci))*pow(t,e[0],mod)*
                    product(pow(z,k,mod) for z,k in zip(xs,e[1:])) for e,(cr,ci) in tab.items())%mod
                assert got==expected,(i,k,t)
            for e,c in tab.items():
                if any(c):print(k,*e,*c,file=out)
    print(i,ns[i-1],len(data["fiber"]),flush=True)

if __name__=="__main__":
    prepare(sys.argv[1],int(sys.argv[2]),Path(sys.argv[3]))
