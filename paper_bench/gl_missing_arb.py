import json, os, subprocess as sp, sys
from pathlib import Path

i=sys.argv[1]
src=json.loads(Path(f"paper_bench/resume_inputs/gl{i}.json").read_text())
roots=src["fiber"]
ks=list(map(int,os.environ["GL_IDS"].split(",")))
assert len(set(ks))==len(ks) and all(1<=k<=len(roots) for k in ks)
out=Path("results");out.mkdir(exist_ok=True)
with (out/f"gl{i}-arb.log").open("w",buffering=1) as f:
    for k in ks:
        src["fiber"]=[roots[k-1]];Path("/tmp/one.json").write_text(json.dumps(src))
        s=sp.check_output(["taskset","-c",str(min(os.sched_getaffinity(0))),"dist/algpath","--arithmetic","arb","--jobs","1","--stats","--hide-solutions","/tmp/one.json"],text=True,timeout=900)
        d,=[json.loads(l) for l in s.splitlines() if l.startswith("{")]
        assert len(d["steplist"])+d["failures"]==1
        print("ROOT",k,json.dumps(d),file=f)
