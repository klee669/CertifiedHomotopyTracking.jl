import csv, os, pathlib, subprocess, time, sys
from pathlib import Path
out=Path("results");out.mkdir(exist_ok=True)
common=Path.home()/".julia"
cpu=min(os.sched_getaffinity(0))
exe=["taskset","-c",str(cpu),"julia","--startup-file=no","--history-file=no","-t1"]
def env(mode):
    return dict(os.environ,JULIA_DEPOT_PATH=f"/tmp/pc-depot-{mode}:{common}:")
def args(mode):
    return exe+["--project=/tmp/pc-"+mode]
name="CertifiedHomotopyTracking"
for mode in ("base","small"):
    depot=Path("/tmp/pc-depot-"+mode);depot.mkdir()
    # Build the two target caches from scratch; reuse identical dependency caches.
    t=time.monotonic()
    with (out/f"cache-{mode}.log").open("w") as log:
        subprocess.run(["/usr/bin/time","-f","BUILD_DRIVER_PEAK_KIB %M"]+args(mode)+["-e",
          "Base.compilecache(Base.identify_package(\"CertifiedHomotopyTracking\"))"],env=env(mode),stdout=log,stderr=subprocess.STDOUT,check=True)
    files=sorted(depot.glob("compiled/v*/"+name+"/*"))
    assert any(p.suffix==".ji" for p in files) and any(p.suffix==".so" for p in files),files
    with (out/"build.tsv").open("a") as f:print(mode,time.monotonic()-t,sum(p.stat().st_size for p in files if p.suffix in (".ji",".so")),sep="\t",file=f)

def status(path):
    return {l.split(":")[0]:int(l.split()[1]) for l in path.read_text().splitlines() if l.endswith(" kB")}
with (out/"observations.tsv").open("w") as f:
    w=csv.writer(f,delimiter="\t")
    w.writerow(["rep","mode","stage","stage_s","rss_kib","hwm_kib","pss_kib"])
    for rep in range(1,7):
        for mode in (("base","small") if rep%2 else ("small","base")):
            start=time.monotonic()
            p=subprocess.Popen(args(mode)+["--compiled-modules=existing","gl11_fixed/live36.jl"],env=env(mode),stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,bufsize=1)
            proc=Path("/proc")/str(p.pid);last=start;seen=[]
            with (out/f"{rep}-{mode}.log").open("w") as log:
                for line in p.stdout:
                    log.write(line);log.flush()
                    if not line.startswith("RSS_STAGE "):continue
                    now=time.monotonic();stage=line.split()[1];seen.append(stage)
                    ss=status(proc/"status");sm=status(proc/"smaps_rollup")
                    # Do not reset VmHWM: final reading is the whole process peak.
                    w.writerow([rep,mode,stage,now-last,ss["VmRSS"],ss["VmHWM"],sm["Pss"]]);f.flush()
                    last=time.monotonic();p.stdin.write("go\n");p.stdin.flush()
            if p.wait()!=0 or seen[-2:]!=["first","second"]:sys.exit(f"failed {mode} rep {rep}: {seen}")
            print("complete",rep,mode,flush=True)
