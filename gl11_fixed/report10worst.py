import csv,json,os,statistics,sys
from pathlib import Path
from statistics import mean
def read(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter="\t"))
def emit(name,s):
    print(s)
    with open(os.environ["GITHUB_OUTPUT"],"a") as f: print(f"{name}={s}",file=f)
if sys.argv[1]=="rank":
    aff=json.loads(Path("paper_bench/gl26_cache.json").read_text())["11"]["roots"]
    rows=[r for f in Path("archive").rglob("unified-*.tsv") for r in read(f)]
    rows.append(dict(id=1,ok="true",hc_s=.057114084,cert_s=22.649245488,tubes=39))
    assert sorted(int(r["id"]) for r in rows)==list(range(1,401))
    stats=[]
    for r in rows:
        i=int(r["id"]);assert r["ok"]=="true";t=float(r["cert_s"])+float(r["hc_s"]);a,steps,fail=aff[str(i)];assert not fail
        stats.append((i,t/a,t-a,t,a,int(r["tubes"]),steps))
    worst=[max(stats,key=lambda e:e[k]) for k in (1,2)]
    emit("ids",",".join(str(s[0]) for s in worst))
    for key,s in zip(("ratio","diff"),worst):
        emit(key,("root%d x%.2f gap%.3f C%.3f A%.3f tubes%d steps%d"%s))
    Path("results").mkdir(exist_ok=True)
    with open("results/rank.csv","w") as f:
        w=csv.writer(f);w.writerow(("root","ratio","gap","cht","alg","tubes","steps"));w.writerows(sorted(stats,key=lambda e:-e[1]))
elif sys.argv[1]=="gl10":
    rows=[r for f in Path("results").glob("unified-*.tsv") for r in read(f)]
    assert sorted(int(r["id"]) for r in rows)==list(range(1,101))
    ok=[r for r in rows if r["ok"]=="true"];agg=lambda k:sum(float(r[k]) for r in ok)
    emit("info",f"GL10 {len(ok)}/100 tubes={agg('tubes'):.0f} hc={agg('hc_s'):.5f} cert={agg('cert_s'):.5f} reject={agg('reject'):.0f} splits={agg('splits'):.0f}")
else:
    for n,i in enumerate(dict.fromkeys(os.environ["IDS"].split(","))):
        rows=read(Path(f"results/worst-{i}.tsv"))
        for p,t in enumerate(("false","true")):
            rr=[r for r in rows if r["opt"]==t];avg=lambda k:mean(float(r[k]) for r in rr)
            m=Path(f"results/match-{i}.txt").read_text().strip()
            emit(f"r{n}p{p}",f"{i} opt{p} time={','.join(r['cert'][:8] for r in rr)} shift={avg('shift'):.3f} upper={avg('upper'):.3f} search={avg('search'):.3f} GB={avg('bytes')/1e9:.3f} tubes={rr[0]['tubes']} reject={rr[0]['reject']} maxk={rr[0]['maxk']} {m}")
