"""Run the four selected roots only; retain original, one-based fiber IDs."""
import json, subprocess, sys
from prepare import setup, circuits

exe=sys.argv[1]
p,doc=setup("dense5d4")
ids=[int(x) for x in sys.argv[2:]]
assert ids==[1,3,47,1014]
circuits(exe,p,dict(doc,fiber=[doc["fiber"][0]]))
for idx in ids:
    root=doc["fiber"][idx-1]
    path=p/f"sample-{idx}.json"
    path.write_text(json.dumps(dict(doc,fiber=[root])))
    with (p/f"rust-{idx}.log").open("w") as log:
        subprocess.run([exe,"--jobs","1","--stats","--arithmetic","arb","--homogenize",str(path)],
                       stdout=log,stderr=subprocess.STDOUT,check=True)
    print(idx,root,(p/f"rust-{idx}.log").read_text(),flush=True)
