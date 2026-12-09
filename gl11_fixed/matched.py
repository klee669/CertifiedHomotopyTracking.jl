"""Compact artifact labels are visible while other shards are still running."""
import csv, json, sys, os
from pathlib import Path
aff=json.loads(Path("paper_bench/gl26_cache.json").read_text())["11"]["roots"]
hom=json.loads(Path("gl11_fixed/hom-steps.json").read_text())
rows=[r for p in Path("results").glob("unified-*.tsv") for r in csv.DictReader(p.open(),delimiter="\t")]
if sys.argv[1]=="all":
    rows.append(dict(id="1",ok="true",hc_s="0.057114084",cert_s="22.649245488",tubes="39"))
ids=[int(r["id"]) for r in rows]
assert len(ids)==len(set(ids)) and ids
ok=[r for r in rows if r["ok"]=="true"]
c=h=a=0.; t=st=ht=win=0
for r in ok:
    i=int(r["id"]);ac,sc,err=aff[str(i)];assert err==0
    cost=float(r["hc_s"])+float(r["cert_s"]);c+=cost;h+=float(r["hc_s"]);a+=ac
    t+=int(r["tubes"]);st+=sc;ht+=hom[i-1];win+=int(cost<ac)
label=f"u_{min(ids)}_{max(ids)}_{len(ids)}_{len(ok)}_{c:.4f}_{a:.4f}_{t}_{st}_{ht}_{h:.4f}_{win}"
print(label)
if "GITHUB_OUTPUT" in os.environ:
    with open(os.environ["GITHUB_OUTPUT"],"a") as f: print(f"label={label}",file=f)
if sys.argv[1]=="all":
    Path("results/matched.txt").write_text(label+"\n")
    assert sorted(ids)==list(range(1,401)) and len(ok)==400
