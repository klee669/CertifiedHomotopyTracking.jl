import json, os, statistics as st, subprocess as sp
from pathlib import Path
from inputs import convert,expression,readgit
R=Path("results");R.mkdir(exist_ok=True)
for i,n in enumerate([10,20,30,40],1):
    d=Path(f"/tmp/srcrow{i}");d.mkdir(exist_ok=True)
    name=f"linear_dense-{n}_all-paths_1"
    data=readgit("/tmp/data","d30c9880c46d3b8b5486b0092570dc8d06a48e32","data/"+name+".json")
    assert len(data["fiber"])==n and data["parameters"]==["t"] and data["path"]==[["0.0"],["1.0"]]
    convert(data,d);(d/"equation.jl").write_text("equation(x0,t)="+expression(data["system"][0],["x0","t"],True)+"\n")
    f=d/"input.json";f.write_text(json.dumps(data));aff=[];hom=[]
    for mode,times in (("aff",aff),("hom",hom)):
        for rep in range(5):
            cmd=["dist/algpath","--jobs","1","--stats","--arithmetic","arb",*(["--homogenize"] if mode=="hom" else []),str(f)]
            s=sp.check_output(cmd,text=True);(R/f"{i}-{mode}-{rep}.log").write_text(s)
            j=next(json.loads(l) for l in s.splitlines() if l.startswith("{"))
            if j["failures"]==0 and len(j["steplist"])==n:times.append(j["time"])
    with (R/f"{i}-cht.log").open("w") as out:
        sp.run(["julia","-t","1","--project=.","paper_bench/gl_scalar.jl",str(d)],stdout=out,stderr=sp.STDOUT,check=True)
    lines=[l.split() for l in (R/f"{i}-cht.log").read_text().splitlines() if l.startswith("CHT ")]
    assert len(lines)==n*5
    cht=st.median([sum(float(l[3]) for l in lines if int(l[1])==j) for j in range(1,6)])
    best=min(st.median(t) for t in (aff,hom) if len(t)==5)
    print("ROW",i,n,cht,aff,hom,"ratio",cht/best,flush=True)
    if any(l[4]!="true" for l in lines) or cht>=5*best:
        print("STOP",i,flush=True);break
