"""One process per input; no root from another process is silently substituted."""
import os
from pathlib import Path
import subprocess
import sys

here=Path(__file__).resolve().parent
out=here/"raw"/"linux"
out.mkdir(exist_ok=True,parents=True)
core=min(os.sched_getaffinity(0))
env=dict(os.environ,MODE="package",RUN_ID="linux",ARCHIVE=str(here))
bad=[]
for spec in sys.argv[1:]:
    system=spec.split(':')[0]
    root_count=len((here/"snapshot"/"inputs"/system/"roots.txt").read_text().splitlines())
    fields=spec.split(':')
    ids=range(1,root_count+1) if len(fields)==1 else (
        range(int(fields[1]),int(fields[2])+1) if len(fields)==3 else list(map(int,fields[1].split(','))))
    print("RUN",spec,len(ids),"CPU",core,flush=True)
    cmd=["/usr/bin/time","-v","-o",str(out/(system+".rss")),"taskset","-c",str(core),
         "julia","--startup-file=no","--project=.","-t1","--heap-size-hint=6G",str(here/"run.jl"),spec]
    with (out/(system+".log")).open("w") as stream:
        rc=subprocess.call(cmd,env=env,stdout=stream,stderr=subprocess.STDOUT)
    count=sum((out/f"{system}-{i}.tsv").exists() for i in ids)
    print("END",spec,"status",rc,"verified",count,"of",len(ids),flush=True)
    if rc!=0 or count!=len(ids):
        bad.append(spec)
        print((out/(system+".log")).read_text()[-2500:],flush=True)
if bad:sys.exit("Incomplete: "+str(bad))
