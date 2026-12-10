import csv,json,os,subprocess as sp,sys
from pathlib import Path
core=str(min(os.sched_getaffinity(0)))
for row in map(int,sys.argv[1:]):
    tag=f"gl{row}";d=Path("coarse_inputs")/tag;out=Path("results")/tag;out.mkdir()
    data=json.loads(Path(f"paper_bench/resume_inputs/{tag}.json").read_text())
    count=len(data["fiber"]);assert count==len((d/"roots.txt").read_text().splitlines())
    large=row in (6,7,8,11,12,13,17,18,21,22,26)
    ids=[1] if large else list(range(1,count+1));data["fiber"]=[data["fiber"][i-1] for i in ids]
    inp=out/"input.json";inp.write_text(json.dumps(data))
    env=dict(os.environ,GL_BATCH="1",GL_MODE="post",GL_IDS=",".join(map(str,ids)),PC_INPUT=tag)
    def run(name,cmd,seconds):
        print(tag,name,len(ids),flush=True)
        with (out/(name+".log")).open("w") as log:
            rc=sp.run(["/usr/bin/time","-f","%M","-o",str(out/(name+".peak")),
                   "timeout","-k","20s",str(seconds),"taskset","-c",core,*cmd],
                   env=env,stdout=log,stderr=sp.STDOUT).returncode
        (out/(name+".status")).write_text(str(rc))
    for mode in ("off","on"):
        cmd=["dist/algpath","--jobs","1","--arithmetic","arb","--stats","--hide-solutions"]
        if mode=="on":cmd+=["--homogenize"]
        cmd.append(str(inp))
        run(mode,cmd,900)
        if (out/(mode+".status")).read_text()=="0":
            run(mode+"mem",["env","LD_PRELOAD=/tmp/meter.so",*cmd],1000)
    run("latest",["julia","-t1","--project=.","gl11_fixed/live36.jl"],1500 if large else 3600)
    p=Path("results/paths.tsv")
    if p.exists():p.rename(out/"latest.tsv")
    run("old",["julia","-t1","--project=.","paper_bench/coarsened.jl",str(d.resolve())],1500 if large else 3600)
    inp.unlink()
