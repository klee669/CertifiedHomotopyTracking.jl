"""Run only the missing pure Arb homogenized column, with one pinned worker."""
import json, os, subprocess, sys
from pathlib import Path

row = int(sys.argv[1])
base = Path(__file__).parent
inp = base / "resume_inputs" / f"gl{row}.json"
n = len(json.loads(inp.read_text())["fiber"])
assert n == json.loads((base / "gl26_cache.json").read_text())[str(row)]["n"]
out = Path("results")
out.mkdir(exist_ok=True)
log = out / f"gl{row}-arb-hom.log"
cmd = ["taskset", "-c", str(min(os.sched_getaffinity(0))), "dist/algpath",
       "--jobs", "1", "--arithmetic", "arb", "--homogenize", "--stats", "--hide-solutions", str(inp)]
with log.open("w") as f:
    print("COMMAND", cmd, "ROOTS", n, file=f, flush=True)
    subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, check=True)
d, = [json.loads(s) for s in log.read_text().splitlines() if s.startswith("{")]
assert len(d["steplist"]) + d["failures"] == n
print("GL",row,"certified",len(d["steplist"]),"of",n,"steps",sum(d["steplist"]),"seconds",d["time"])
