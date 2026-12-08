"""Import only matching jobs=1 affine pure Arb archive records."""
import sys, subprocess as sp, json
from pathlib import Path
from gl26_inputs import ROWS
archive,repo=map(Path,sys.argv[1:])
cached={}
for i in ROWS:
    p=next(archive.rglob(f"{i}-algpath-arb.log")); lines=p.read_text().splitlines()
    n=json.loads(p.with_name(f"{i}-meta.json").read_text())["listed"]
    entry={"n":n,"roots":{}}
    for l in lines:
        if l.startswith("{"):
            d=json.loads(l)
            assert len(d["steplist"])+d["failures"]==n
            entry["whole"]=[d["time"],sum(d["steplist"]),d["failures"]]
    if "whole" not in entry:
        ref=f"origin/codex/gl-continued-{i}-arb"
        old=sp.run(["git","-C",repo,"show",f"{ref}:ledger/{i}-algpath-arb.log"],capture_output=True,text=True)
        for l in old.stdout.splitlines():
            if l.startswith("RUST_ROOT "):
                _,k,raw=l.split(" ",2);d=json.loads(raw)
                assert len(d["steplist"])+d["failures"]==1
                entry["roots"][k]=[d["time"],sum(d["steplist"]),d["failures"]]
    cached[i]=entry
Path(__file__).with_name("gl26_cache.json").write_text(json.dumps(cached))
print("Row aggregates:",sum("whole" in x for x in cached.values()),"extra path records:",sum(len(x["roots"]) for x in cached.values()))
