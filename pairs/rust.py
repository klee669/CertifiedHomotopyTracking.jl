import csv, json, statistics, subprocess, sys, os
from pathlib import Path
here=Path(__file__).resolve().parent
data=here/"data"
results=Path("compare")
results.mkdir(exist_ok=True)
with open(data/"baseline.tsv") as f:
    records=list(csv.DictReader(f,delimiter='\t'))
for row in records:
    name=row["system"]+"-"+row["root"]
    if name=="gl24-100":continue
    for rep in range(1,4):
        for mode in (["off","on"] if rep%2==1 else ["on","off"]):
            cmd=[sys.argv[1],"--jobs","1","--stats","--hide-solutions","--arithmetic","arb"]
            if mode=="on":cmd.append("--homogenize")
            cmd.append(str(data/name/"rust.json"))
            p=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=120)
            (results/f"{name}-{mode}-{rep}.log").write_text(p.stdout)
            if p.returncode:
                print(name,mode,p.returncode,p.stdout[-400:])
                continue
            lines=p.stdout.splitlines()
            s,=[json.loads(l) for l in lines if l.startswith('{"failures":')]
            if s["failures"]:print("failed",name,mode);continue
            B,=s["steplist"]
            a,=[l for l in lines if l.startswith("AUDIT ")]
            builds,W=map(int,a.split()[1:])
            assert B<=builds<=W<=4*builds
            boxes=[json.loads(l[4:]) for l in lines if l.startswith("BOX ")]
            assert len(boxes)==2
            print("RUST",name,mode,rep,B,W,builds,s["time"],s["overheadtime"],"matched",B==int(row[mode]),flush=True)
