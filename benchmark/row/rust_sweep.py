import csv
import json
import os
import pathlib
import subprocess
import sys
from fractions import Fraction

out = pathlib.Path("results")
with open("benchmark/row/mac/targets.csv") as f:
    for seed, *raw in csv.reader(f):
        q = list(map(Fraction, raw))
        goal = [f"{a} {'-' if b < 0 else '+'} ({abs(b)})*I" for a,b in zip(q[::2], q[1::2])]
        for m in (3,5,7):
            if os.environ.get("ONLY_M",str(m))!=str(m) or os.environ.get("ONLY_SEED",seed)!=seed: continue
            system = [f"2*({x}-{p}) - {2*m}*l*(x^2+y^2)^{m-1}*{x}" for x,p in zip("xy","ab")]
            data = dict(system=system+["2*(z-d) + 4*l*z^3",f"z^4-(x^2+y^2)^{m}"],
                        variables=list("xyzl"),parameters=list("abd"),
                        path=[[str(1-Fraction(m,4)),"0","3/2"],goal],fiber=[["1","0","1","1/4"]])
            case = out / f"seed{seed}-m{m}.json"
            case.write_text(json.dumps(data))
            for rep in (1,2):
                cmd = ["taskset","-c",os.environ["CPU"],sys.argv[1],"--jobs","1","--stats","--arithmetic","arb",str(case)]
                try:
                    proc = subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=int(os.environ.get("CASE_BUDGET","90")))
                    log = proc.stdout
                    rows = [json.loads(l) for l in log.splitlines() if l.startswith("{")]
                    ok = proc.returncode==0 and rows and rows[-1].get("failures")==0 and len(rows[-1]["steplist"])==1
                except subprocess.TimeoutExpired:
                    log = "budget exceeded"; ok = False
                (out/f"rust-{seed}-{m}-{rep}.log").write_text(log)
                if "Unrecognized token" in log: raise ValueError(log)
                if not ok: break
