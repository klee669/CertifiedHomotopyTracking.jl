import csv, os, subprocess, time
from pathlib import Path

out=Path("results")
core=str(min(os.sched_getaffinity(0)))
modes=["baseline","eager","lazy","original"]
with (out/"bench.tsv").open("w") as f:
    w=csv.writer(f,delimiter="\t")
    w.writerow("case pair mode rep cold_s path_s tubes rejected links end".split())
    for tag,root in (("gl36","1"),("gl11","101")):
        reference=None
        for pair in range(2):
            for mode in modes[::1 if pair==0 else -1]:
                key=f"{tag}-{pair}-{mode}"
                snapshot=out/(key+".audit")
                env=dict(os.environ,PC_INPUT=tag,PC_ROOT=root,TUBE_AUDIT=str(snapshot),
                         NODE_EVALUATOR="original" if mode=="original" else "rebuilt",
                         UPPER_POLICY="eager" if mode=="eager" else "lazy")
                driver=Path("/tmp/legacy" if mode=="baseline" else ".")/"gl11_fixed/live36.jl"
                args=["taskset","-c",core,"julia","-t1","--compiled-modules=existing","--project=.",str(driver)]
                reps=[]
                with (out/(key+".log")).open("w") as log:
                    start=time.monotonic()
                    with subprocess.Popen(args,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True) as p:
                        for line in p.stdout:
                            if line.strip()=="STAMP first": cold=time.monotonic()-start
                            log.write(line)
                            if line.startswith("PATH "):
                                _,rep,path,tubes,rejected,links,end=line.split()
                                w.writerow([tag,pair,mode,rep,cold,path,tubes,rejected,links,end])
                                f.flush(); reps.append(int(rep))
                        if p.wait()!=0 or reps!=list(range(5)):raise RuntimeError(key)
                sig=snapshot.read_bytes()
                if reference is None:reference=sig
                if reference!=sig:raise RuntimeError(f"tube mismatch: {key}")
                print("verified",key,flush=True)
