"""Run exact input fibers on a native algpath executable. Preserve failures and CLI timing."""
from pathlib import Path
import argparse,json,subprocess,time
p=argparse.ArgumentParser()
p.add_argument("executable");p.add_argument("out",type=Path);p.add_argument("--budget",type=int,default=90)
p.add_argument("--mode",choices=["arb","arb-reckless"],default="arb")
args=p.parse_args();args.out.mkdir(parents=True,exist_ok=False)
for f in sorted((Path(__file__).resolve().parent/"inputs").glob("*.json")):
    for j in range(3):
        prefix=args.out/f"{f.stem}-{j}"
        start=time.perf_counter()
        try:
            proc=subprocess.run([args.executable,"--jobs","1","--stats","--arithmetic",args.mode,str(f)],timeout=args.budget,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
            sec=time.perf_counter()-start
            log=proc.stdout
            rows=[json.loads(s) for s in log.splitlines() if s.startswith("{")]
            status="ok" if proc.returncode==0 and rows and rows[-1]["failures"]==0 and len(rows[-1]["steplist"])==1 else "failed"
        except subprocess.TimeoutExpired as e:
            sec=time.perf_counter()-start;status="timeout";log=e.stdout or "";log=log.decode() if isinstance(log,bytes) else log
        prefix.with_suffix(".log").write_text(log)
        prefix.with_suffix(".json").write_text(json.dumps({"status":status,"wall_s":sec,"mode":args.mode}))
        if status!="ok":break
