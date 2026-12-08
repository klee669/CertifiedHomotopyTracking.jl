"""One row/method per Linux job. Preserve partial results on a guard stop."""
import json,os,subprocess as sp,sys,time,threading
from pathlib import Path
from gl26_inputs import prepare
mode=sys.argv[2]
coarse=os.environ.get("GL_COARSE")=="1"
if coarse:
    i=sys.argv[1];path=Path("coarse_inputs")/i
    assert mode in ("post","online") and path.is_dir()
else:
    i=int(sys.argv[1]);path=Path("/tmp")/f"glrow{i}"
    prepare("/tmp/data",i,path)
out=Path("results");out.mkdir(exist_ok=True)
log=out/f"gl{i}-{mode}.log"
core=str(min(os.sched_getaffinity(0)))
if mode=="arb":
    cache=json.loads(Path(__file__).with_name("gl26_cache.json").read_text())[str(i)]
    with log.open("w",buffering=1) as f:
        if "whole" in cache:
            print("WHOLE_CACHED",cache["whole"],file=f);sys.exit(0)
        data=json.loads((path/"input.json").read_text());roots=data["fiber"]
        assert len(roots)==cache["n"]
        for k,x in enumerate(roots,1):
            if str(k) in cache["roots"]:
                print("CACHED",k,cache["roots"][str(k)],file=f);continue
            data["fiber"]=[x];one=path/"one.json";one.write_text(json.dumps(data))
            s=sp.check_output(["taskset","-c",core,"dist/algpath","--arithmetic","arb","--jobs","1","--stats","--hide-solutions",one],text=True)
            d=next(json.loads(l) for l in s.splitlines() if l.startswith("{"))
            assert len(d["steplist"])+d["failures"]==1
            print("ROOT",k,json.dumps(d),file=f)
            if k%10==0:print("algpath",i,k,flush=True)
    sys.exit(0)
env=dict(os.environ,GL_MODE=mode,OPENBLAS_NUM_THREADS="1")
driver="paper_bench/coarsened.jl" if coarse and os.environ.get("GL_DIRECT")!="1" else "paper_bench/gl26.jl"
proc=sp.Popen(["taskset","-c",core,"julia","-t1","--heap-size-hint=3G","--project=.",driver,str(path)],env=env,stdout=sp.PIPE,stderr=sp.STDOUT,text=True)
state={"k":None,"clock":time.monotonic(),"guard":None}
def watch():
    while proc.poll() is None:
        try:
            status=Path(f"/proc/{proc.pid}/status").read_text()
            rss=next(int(l.split()[1]) for l in status.splitlines() if l.startswith("VmRSS:"))
        except (FileNotFoundError,StopIteration,ProcessLookupError):return
        dt=time.monotonic()-state["clock"];k=state["k"]
        why=("rss>6GiB" if rss>6*1024**2 else "warmup/setup>25min" if k in (None,0) and dt>1500 else "one_path>15min" if k and dt>900 else None)
        if why:
            state["guard"]=(k,why,round(dt,1),rss);proc.kill();return
        time.sleep(3)
t=threading.Thread(target=watch,daemon=True);t.start()
with log.open("w",buffering=1) as f:
    for l in proc.stdout:
        f.write(l)
        if l.startswith("BEGIN "):state.update(k=int(l.split()[1]),clock=time.monotonic())
        if l.startswith(("DONE ","ERROR ","PHASE_NS ")):print(i,mode,l.strip(),flush=True)
    rc=proc.wait()
    print("EXIT",rc,"GUARD",state["guard"],file=f)
if state["guard"]: print("GUARD",i,mode,state["guard"],flush=True)
elif rc:sys.exit(rc)
