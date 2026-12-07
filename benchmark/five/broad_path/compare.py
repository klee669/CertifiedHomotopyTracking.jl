"""Summarize warm timings per path. No failed or missing trial contributes a time."""
import csv,statistics,sys,collections,math
from pathlib import Path
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
rows=collections.defaultdict(list)
for r in csv.reader((root/"runs.tsv").open(),delimiter="\t"):
    rows[r[0]].append(r[1:])
with (root/"summary.tsv").open("w") as f:
    w=csv.writer(f,delimiter="\t")
    w.writerow("case status hc_points boxes depth hc_ms cert1_ms cert2_ms hc_plus_1_ms hc_plus_2_ms speedup".split())
    for k,rs in rows.items():
        hs=[r for r in rs if r[0]=="HC"]
        if not hs or not any(r[0]=="endpoint" for r in rs):
            w.writerow([k,"unresolved_or_incomplete"]);continue
        c=[r for r in rs if r[0]=="cert" and r[2]=="true"]
        h=1000*statistics.median(map(float,hs[-1][2:]))
        t=[1000*statistics.median(float(r[3]) for r in c if r[1]==str(i)) for i in (1,2)]
        w.writerow([k,"ok",hs[-1][1],c[-1][6],c[-1][7],*[round(v,6) for v in (h,*t,h+t[0],h+t[1],(h+t[0])/(h+t[1]))]])
