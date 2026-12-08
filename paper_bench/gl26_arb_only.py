import json
import os
from pathlib import Path
import subprocess as sp
import sys

from gl26_inputs import REV
from inputs import readgit

row = int(sys.argv[1])
n = {17:256, 25:100, 26:100}[row]
cache = json.loads(Path(__file__).with_name("gl26_cache.json").read_text())[str(row)]
assert not cache["roots"] and "whole" not in cache and cache["n"] == n
name = readgit("/tmp/data", REV, "tables/all/entries.json")["data_list"][row-1]
rel = "data/" + name + ".json"
raw = sp.check_output(["git", "-C", "/tmp/data", "show", REV+":"+rel])
assert len(json.loads(raw)["fiber"])==n
inp = Path("/tmp/input.json")
inp.write_bytes(raw)
out = Path("results")
out.mkdir(exist_ok=True)
log = out/f"gl{row}-arb.log"
cmd = ["taskset","-c",str(min(os.sched_getaffinity(0))),"dist/algpath",
       "--jobs","1","--arithmetic","arb","--stats","--hide-solutions",str(inp)]
print(row,name,n,cmd,flush=True)
with log.open("w") as f:
    sp.run(cmd,stdout=f,stderr=sp.STDOUT,check=True)
d = next(json.loads(l) for l in log.read_text().splitlines() if l.startswith("{"))
assert len(d["steplist"])+d["failures"]==n
print(row,len(d["steplist"]),d["failures"],sum(d["steplist"]),d["time"],flush=True)
