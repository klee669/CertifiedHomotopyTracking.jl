"""Only absent algpath modes. Exit codes, raw JSON and OS RSS remain separate."""
import json,os,subprocess
from pathlib import Path
root=Path(__file__).resolve().parent
out=root/'reference'
out.mkdir(exist_ok=True)
core=str(min(os.sched_getaffinity(0)))
cases=root/'rust-inputs'
for f in sorted(cases.rglob('*.json')):
    tag=f.stem if f.parent==cases else f.parent.name
    n=len(json.loads(f.read_text())['fiber'])
    assert n==len((root/"snapshot"/"inputs"/tag/"roots.txt").read_text().splitlines())
    modes=['reckless']+(['arb-hom'] if tag.startswith('lines') else [])
    for mode in modes:
        s=out/(tag+'-'+mode)
        cmd=['/usr/bin/time','-f','%M','-o',str(s)+'.rss','taskset','-c',core,
             'dist/algpath','--jobs','1','--stats','--hide-solutions','--arithmetic',
             'arb' if mode=='arb-hom' else mode]
        if mode=='arb-hom':cmd+=['--homogenize']
        cmd.append(str(f))
        print('START',tag,n,mode,flush=True)
        with s.with_suffix('.log').open('w') as log:
            rc=subprocess.call(cmd,stdout=log,stderr=subprocess.STDOUT)
        info=[json.loads(l) for l in s.with_suffix('.log').read_text().splitlines() if l.startswith('{"failures"')]
        d=info[-1] if info else {}
        s.with_suffix('.status').write_text(str(rc))
        print(tag,mode,'status',rc,'success',len(d.get('steplist',[])),'/',n,
              'steps',sum(d.get('steplist',[])),'seconds',d.get('time'),flush=True)
