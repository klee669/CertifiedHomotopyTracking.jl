"""Extract the effective, post-path-composition Jacobian. Only coupled lacks a reference run."""
import glob, json, os, subprocess, sys
from pathlib import Path
sys.path.insert(0,"bench_replay")
from translate import translate

out=Path("results")
out.mkdir(exist_ok=True)
for file in sorted(Path("bench_family/inputs").glob("*.json")):
    tag=file.stem
    slp=out/(tag+".slp")
    env=dict(os.environ,JAC_SLP=str(slp.resolve()),JAC_ONLY="1")
    cmd=[sys.argv[1],"--jobs","1","--stats","--arithmetic","arb",str(file)]
    if tag.startswith("coupled"):
        env.pop("JAC_ONLY")
    proc=subprocess.run(cmd,env=env,capture_output=True,text=True,check=True)
    if tag.startswith("coupled"):
        (out/(tag+".log")).write_text(proc.stdout)
    (out/(tag+".jl")).write_text(translate(slp,json.loads(file.read_text())["variables"],"jac_"+tag.replace("-","_")))
