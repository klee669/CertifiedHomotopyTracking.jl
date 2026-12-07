import json,subprocess,time,statistics,sys
from pathlib import Path
from inputs import readgit,convert,expression

case=sys.argv[1]
out=Path('results');out.mkdir(exist_ok=True)
p=Path('/tmp/input');p.mkdir(exist_ok=True)
if case=='d20':
    data=readgit('/tmp/data','d30c9880c46d3b8b5486b0092570dc8d06a48e32','data/linear_dense-20_all-paths_1.json')
    convert(data,p)
    (p/'coeff.jl').write_text('equation(x0,t)='+expression(data['system'][0],['x0','t'],True)+'\n')
    starts=range(1,21)
else:
    data=json.loads(Path('bench_cubic/inputs',case+'.json').read_text())
    starts=[1]
for i in starts:
    path=p/'single.json'
    path.write_text(json.dumps(dict(data,fiber=[data['fiber'][i-1]])))
    for rep in range(4):
        tic=time.perf_counter()
        q=subprocess.run(['dist/algpath','--jobs','1','--arithmetic','arb','--stats','--hide-solutions',str(path)],text=True,capture_output=True,check=True)
        w=time.perf_counter()-tic
        s=next(json.loads(l) for l in q.stdout.splitlines() if l.startswith('{'))
        assert not s['failures'] and len(s['steplist'])==1
        print('RUST',case,i,rep,s['time'],s['overheadtime'],w,s['steplist'][0],s['maxpreclist'][0],flush=True)
