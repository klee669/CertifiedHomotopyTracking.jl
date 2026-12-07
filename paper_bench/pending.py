import json, subprocess
from pathlib import Path
from resume import saved

cht=[];rust=[]
for shard in range(8):
    ref=f'refs/remotes/pilot/s{shard}'
    files=subprocess.check_output(['git','ls-tree','-r','--name-only',ref,'results'],text=True).splitlines()
    def read(f):
        return subprocess.check_output(['git','show',ref+':'+f],text=True)
    for f in files:
        if not f.endswith('-meta.json'):continue
        d=json.loads(read(f)); idx=d['id']; n=d['listed']
        if idx in (19,20):continue
        if d['cht_eligible']:
            for mode in ['track','post1','post2']:
                if len(saved(read(f'results/{idx}-{mode}.log'))) < n:
                    cht.append(dict(row=idx,mode=mode))
        if d['rust_eligible']:
            for mode,tag in [('arb','algpath-arb'),('reckless','algpath-reckless'),('counted','counted-arb')]:
                log=read(f'results/{idx}-{tag}.log')
                stats=[json.loads(l) for l in log.splitlines() if l.startswith('{')]
                if not stats or len(stats[-1]['steplist'])+stats[-1]['failures']!=n or 'PROCESS 0 ' not in log:
                    rust.append(dict(row=idx,mode=mode))
# Full-fiber results for smaller rows become available first.
for name,matrix in [('cht',cht),('rust',rust)]:
    matrix.sort(key=lambda x:(x['row'],x['mode']))
    print(f'{name}='+json.dumps({'include':matrix},separators=(',',':')))
