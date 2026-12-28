"""Summarize paired measurements, excluding warm-up and incomplete starts."""
from collections import defaultdict
import csv
from pathlib import Path
import sys
from statistics import median

methods = ("lazy","eager","jl_off","jl_on","arb_off","arb_on")


def report(folder, specs):
    by_tag=defaultdict(dict)
    for f in sorted(folder.rglob("*.paired.tsv")):
        with f.open() as inp:
            for row in csv.DictReader(inp,delimiter="\t"):
                if row["round"]=="0":
                    continue
                key=int(row["root"]),int(row["round"]),row["method"]
                rows=by_tag[row["system"]]
                assert key not in rows
                rows[key]=row
    out=["### Two rounds, seconds (see cpu_id for affinity)",
         "Counts and times below use only starts successful twice in all six methods. Post: tubes / HC included / HC excluded. Direct and algpath: steps / time. Rust uses Arb tracking time, excluding the initial fiber.",
         "", "|System|Paired / intended|Lazy|Eager|Julia off|Julia on|algpath off|algpath on|",
         "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for spec in specs:
        tag,*bounds=spec.split(":")
        n=len((Path(__file__).parent/"inputs"/tag/"roots.txt").read_text().splitlines())
        a,b=map(int,bounds) if bounds else (1,n)
        rows=by_tag[tag]
        def ok(i,m):
            return all(rows.get((i,r,m),{}).get("status")=="success" for r in (1,2))
        ids=[i for i in range(a,b+1) if all(ok(i,m) for m in methods)]
        def total(m,k):
            return sum(median(float(rows[i,r,m][k]) for r in (1,2)) for i in ids)
        def cell(m):
            if not ids:
                return "n/a"
            txt=f"{total(m,'B'):g} / {total(m,'total_s'):.5g}"
            return txt+(f" / {total(m,'cert_s'):.5g}" if m in methods[:2] else "")
        out.append("|"+"|".join([spec,f"{len(ids)}/{b-a+1}",*map(cell,methods)])+"|")
    out+=["","Successful starts per mode, same order as above (both rounds):",""]
    for tag,rows in sorted(by_tag.items()):
        counts=[sum(all(rows.get((i,r,m),{}).get("status")=="success" for r in (1,2))
                    for i in set(k[0] for k in rows)) for m in methods]
        flags=sum(x["endpoint"] in ("disjoint","no_affine") for x in rows.values())
        jit=sum(float(x["jit_s"] or 0)>0 or float(x["hc_jit_s"] or 0)>0 for x in rows.values())
        out.append(f"- {tag}: {counts}; endpoint flags: {flags}; rows with JIT: {jit}")
    text="\n".join(out)+"\n"
    (folder/"summary.md").write_text(text)
    print(text)


if __name__=="__main__":
    report(Path(sys.argv[1]), sorted(p.name for p in (Path(__file__).parent/"inputs").iterdir()))
