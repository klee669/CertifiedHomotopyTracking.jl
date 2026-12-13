from pathlib import Path
import os,sys,subprocess,csv
out=Path("direct")
out.mkdir(exist_ok=True)
core=str(min(os.sched_getaffinity(0)))
failed=[]
for arg in sys.argv[1:]:
    tag,*span=arg.split(':')
    n=len((Path("stage8/snapshot/inputs")/tag/"roots.txt").read_text().splitlines())
    expect=list(range(1,n+1)) if not span else list(range(int(span[0]),int(span[1])+1))
    for mode in ['affine','hom']:
        stem=out/('-'.join([tag,mode]+span))
        print('START',stem,len(expect),flush=True)
        cmd=['/usr/bin/time','-f','%M','-o',str(stem)+'.rss','taskset','-c',core,
             'julia','--startup-file=no','--project=.','-t1','--heap-size-hint=6G',
             'stage8/direct/run.jl',tag,mode,str(stem)+'.tsv',*span]
        with stem.with_suffix('.log').open('w') as f:
            rc=subprocess.call(cmd,stdout=f,stderr=subprocess.STDOUT)
        stem.with_suffix('.status').write_text(str(rc))
        path=stem.with_suffix('.tsv')
        rows=list(csv.DictReader(path.open(),delimiter='\t')) if path.exists() else []
        print(stem,rc,len(rows),sum(r['ok']=='true' for r in rows),flush=True)
        if rc or [int(r['root']) for r in rows]!=expect:
            failed.append(str(stem))
            print(stem.with_suffix('.log').read_text()[-1800:],flush=True)
if failed:sys.exit(str(failed))
