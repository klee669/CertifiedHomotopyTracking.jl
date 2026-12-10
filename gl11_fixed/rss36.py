import csv, os, subprocess as sp, sys, time
from pathlib import Path
rep=sys.argv[1]
cmd=["julia","--startup-file=no","--history-file=no","-t1","--project=.","gl11_fixed/buildonly36.jl"]
p=sp.Popen(cmd,stdin=sp.PIPE,stdout=sp.PIPE,text=True,bufsize=1)
proc=Path("/proc")/str(p.pid)
last=time.monotonic()
with open(f"results/rss-{rep}.tsv","w") as f:
    w=csv.writer(f,delimiter="\t");w.writerow(["stage","seconds","rss","peak","anon","file","pss","private_dirty","swap"])
    for line in p.stdout:
        print(line,end="",flush=True)
        if not line.startswith("RSS_STAGE "):continue
        now=time.monotonic()
        def stats(path):
            return {l.split(":")[0]:int(l.split()[1]) for l in path.read_text().splitlines() if l.endswith(" kB")}
        s=stats(proc/"status");m=stats(proc/"smaps_rollup")
        w.writerow([line.split()[1],now-last,s["VmRSS"],s["VmHWM"],s["RssAnon"],s["RssFile"],m["Pss"],m["Private_Dirty"],s["VmSwap"]]);f.flush()
        (proc/"clear_refs").write_text("5\n")
        last=time.monotonic();p.stdin.write("go\n");p.stdin.flush()
if p.wait(): raise SystemExit(p.returncode)
