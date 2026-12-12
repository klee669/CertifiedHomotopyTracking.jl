import csv, json, os, re, subprocess, sys, time
from pathlib import Path
from prepare import setup,circuits

exe=str(Path("dist/algpath").resolve())
core=str(min(os.sched_getaffinity(0)))
failed=[]
for tag in sys.argv[1:]:
    p,doc=setup(tag)
    modes=["post","jl-off","jl-on","rust-off","rust-on"]
    if tag in ["gl1","gl2","gl3","gl4","gl5"]:modes=["jl-off","jl-on"]
    # Resume only measurements invalidated by driver/build errors in run
    # 48860734876. A numerical rejection is a measured result, not missing.
    modes=["post"] if not (tag.startswith("gl") and tag!="gl6") else []
    if tag.startswith("seed"):modes+=["jl-off","jl-on"]
    if tag in ("dense4d4","dense5d3","wilk29","wilk30") or tag.startswith("seed2-"):
        modes+=["rust-off","rust-on"]
    try:
        if "jl-on" in modes:circuits(exe,p,doc)
    except Exception as e:
        print("chart export failed:",tag,e,flush=True)
        failed.append((tag,"chart export"))
        modes=[m for m in modes if not m.startswith("jl")]
    for mode in modes:
        rust=mode.startswith("rust")
        if rust:
            cmd=[exe,"--jobs","1","--stats","--arithmetic","arb","--hide-solutions"]
            if mode=="rust-on":cmd+=["--homogenize"]
            cmd+=[str(p/"full.json")]
        else:
            cmd=["julia","-t1","--project=.","bench_bulk/run.jl",tag,mode]
        for meter in ([False,True] if rust else [False]):
            name=mode+("-mem" if meter else "")
            wall=7800 if tag=="dense5d4" else 3900
            timed=["/usr/bin/time","-f","%M","-o",str(p/(name+".rss")),
                   "timeout","-k","15s",str(wall),"taskset","-c",core]
            if meter:timed+=["env","LD_PRELOAD="+str(Path("dist/meter.so").resolve())]
            print(tag,name,"start",flush=True)
            with (p/(name+".log")).open("w") as log:
                rc=subprocess.run(timed+cmd,stdout=log,stderr=subprocess.STDOUT).returncode
            (p/(name+".status")).write_text(str(rc))
            print(tag,name,"status",rc,(p/(name+".log")).read_text()[-1100:],flush=True)
            if rc:
                failed.append((tag,name,rc));break
print("errors",failed,flush=True)
sys.exit(bool(failed))
