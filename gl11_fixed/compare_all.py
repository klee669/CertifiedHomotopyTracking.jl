import csv, json, os, statistics
from pathlib import Path

def read(folder, pattern):
    return [r for p in Path(folder).rglob(pattern) for r in csv.DictReader(p.open(), delimiter="\t")]

def index(rows):
    result={int(r["id"]):r for r in rows}
    assert len(result)==len(rows)
    return result

old=index(read("old","unified-*.tsv"))
new=index(read("results","new-*.tsv"))
aff=json.loads(Path("paper_bench/gl26_cache.json").read_text())["11"]["roots"]
for i in (1,101):
    raw=read(f"old{i}",f"{i}-path.tsv")
    for opt,table in (("true",new),("false",old)):
        r=[s for s in raw if s["opt"]==opt]
        assert len(r)==6
        med=lambda k:statistics.median(float(v[k]) for v in r)
        table[i]=dict(ok="true",hc_s=med("hc"),cert_s=med("cert"),total=med("total"),bytes=med("certbytes"),fullbytes=med("bytes"),tubes=r[0]["tubes"],reject=r[0]["reject"],merged_nodes=r[0]["inside"],links=r[0]["links"],splits=r[0]["splits"],qmax=max(float(q["contain"]) for q in r))
assert set(old)==set(new)==set(range(1,401))
matched=[]
for i in sorted(new):
    u,v=old[i],new[i]
    if "false" in (u["ok"],v["ok"]):
        print("failed",i,u,v);continue
    a,s,err=aff[str(i)];assert err==0
    item=dict(id=i,alg_s=a,alg_steps=s,qmax=float(v["qmax"]),fullbytes=float(v["fullbytes"]))
    for name,row in (("old",u),("new",v)):
        for k in ("tubes","links","reject","merged_nodes","splits","hc_s","bytes"):
            item[name+"_"+k]=float(row[k])
        item[name+"_total"]=float(row.get("total",float(row["hc_s"])+float(row["cert_s"])))
    matched.append(item)
with open("results/matched.csv","w") as f:
    w=csv.DictWriter(f,fieldnames=list(matched[0]));w.writeheader();w.writerows(matched)
def S(k):return sum(r[k] for r in matched)
def same(k):return sum(r["new_"+k]==r["old_"+k] for r in matched)
data=dict(counts=f"complete={len(matched)} sameT={same('tubes')} sameL={same('links')} tubes={S('old_tubes'):.0f},{S('new_tubes'):.0f} links={S('old_links'):.0f},{S('new_links'):.0f} alg_steps={S('alg_steps')}",
    times=f"seconds old={S('old_total'):.5f} new={S('new_total'):.5f} alg={S('alg_s'):.5f} hc={S('old_hc_s'):.4f},{S('new_hc_s'):.4f}",
    bytes=f"certGB old={S('old_bytes')/1e9:.6f} new={S('new_bytes')/1e9:.6f} newFullGB={S('fullbytes')/1e9:.6f}",
    audit=f"sameReject={same('reject')} sameMerged={same('merged_nodes')} sameSplit={same('splits')} qmax={max(r['qmax'] for r in matched):.9f} fasterOld={sum(r['new_total']<r['old_total'] for r in matched)} fasterAlg={sum(r['new_total']<r['alg_s'] for r in matched)}")
with open(os.environ["GITHUB_OUTPUT"],"a") as f:
    for k,v in data.items():print(k+"="+v,file=f);print(k,v)
