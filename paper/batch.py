"""One process per input shard; each start stays on one pinned CPU."""
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
from inputs import load
from report import report

out = Path("out")
out.mkdir(exist_ok=True)
starts = Path("starts")
starts.mkdir(exist_ok=True)
core = min(os.sched_getaffinity(0))
(out/"cpu_id").write_text(str(core))


def parse_arb(row):
    prefix = out/"-".join(row[k] for k in ("system","root","round","method"))
    lines = prefix.with_suffix(".log").read_text().splitlines()
    stats, = [json.loads(line) for line in lines if line.startswith("{") and '"steplist"' in line]
    assert len(stats['steplist'])+stats['failures']==1
    row.update(status="failed" if stats['failures'] else "success",
               total_s=stats['time'], overheadtime=stats['overheadtime'],
               process_peak_B=int(prefix.with_suffix(".rss").read_text())*1024)
    if not stats['failures']:
        row.update(B=stats['steplist'][0], bits=stats['maxpreclist'][0])


def run(spec):
    tag, *bounds=spec.split(':')
    data=load(tag)
    roots=data.pop('fiber')
    a,b=map(int,bounds) if bounds else (1,len(roots))
    assert 1<=a<=b<=len(roots)
    for i in range(a,b+1):
        (starts/f"{tag}-{i}.json").write_text(json.dumps(dict(data,fiber=[roots[i-1]])))
    cmd=["/usr/bin/time","-v","-o",str(out/f"{tag}.rss"),"taskset","-c",str(core),
         "julia","--startup-file=no","--project=.","-t1","--heap-size-hint=6G",
         "paper/measure.jl",tag,str(a),str(b)]
    print("START",spec,core,flush=True)
    with (out/f"{tag}.log").open("w") as log:
        rc=subprocess.call(cmd,stdout=log,stderr=subprocess.STDOUT)
    if rc:
        print((out/f"{tag}.log").read_text()[-2500:])
    with (out/f"{tag}.tsv").open() as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    for row in rows:
        if row["status"]=="parse":
            try:
                parse_arb(row)
            except Exception as err:
                print("Rust statistics error",row,err)
                row["status"]="stats_error"
    with (out/f"{tag}.paired.tsv").open('w') as f:
        writer=csv.DictWriter(f, list(rows[0])+["overheadtime"], delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    assert rc==0 and len(rows)==6*(1+2*(b-a+1))
    return not any(r["status"] in ("exception","stats_error","cli_failure") for r in rows)


bad=[]
for spec in sys.argv[1:]:
    try:
        if not run(spec):
            bad.append(spec)
    except Exception as err:
        print("Driver error:", spec, repr(err),flush=True)
        bad.append(spec)
report(out,sys.argv[1:])
if bad:
    sys.exit("Incomplete measurements: "+str(bad))
