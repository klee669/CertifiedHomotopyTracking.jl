import json, os, subprocess, sys, time
from pathlib import Path
from inputs import convert, readgit

out=Path('results'); out.mkdir(exist_ok=True)
rows=readgit('/tmp/data','HEAD','tables/all/table.json')['table']
names=readgit('/tmp/data','HEAD','tables/all/entries.json')['data_list']
shard=int(sys.argv[1])
cpus=sorted(os.sched_getaffinity(0))
def physical(c):
    d=Path(f'/sys/devices/system/cpu/cpu{c}/topology')
    return tuple((d/k).read_text().strip() for k in ('physical_package_id','core_id'))
pair=[cpus[0],next((c for c in cpus if physical(c)!=physical(cpus[0])),cpus[-1])]
def run(cmd,log,limit,two=False):
    tic=time.monotonic()
    with open(out/log,'w',buffering=1) as f:
        print('COMMAND',cmd,'budget',limit,'cpus',pair if two else pair[:1],file=f)
        try:
            p=subprocess.run(['taskset','-c',','.join(map(str,pair if two else pair[:1])),*cmd],
                             stdout=f,stderr=subprocess.STDOUT,timeout=limit)
            status=p.returncode
        except subprocess.TimeoutExpired:
            status='TIMEOUT'
        print('PROCESS',status,'seconds',time.monotonic()-tic,file=f)
    print(log,status,round(time.monotonic()-tic,2),flush=True)
    return status

if shard==0:
    run(['dist/kernel'],'rust-kernel.log',30)
    run(['julia','--project=.','paper_bench/kernel.jl'],'nemo-kernel.log',120)
    (out/'rust-flint.txt').write_bytes(Path('dist/rust-flint.txt').read_bytes())

# Balance high-dimensional Newton cases and the multi-root families separately.
groups=[[1,9,31,17,7],[2,10,32,18,8],[3,15,33,19,12],[4,16,34,20,13],
        [5,24,36,21,14],[6,27,39,22,35],[11,25,37,28,23],[30,40,41,26,38,29]]
assert sorted(sum(groups,[]))==list(range(1,42))
for idx in groups[shard]:
    row=[a['str'] for a in rows[idx-1]]
    name=names[idx-1]
    n,degree,nroots=map(int,row[1:4])
    info=dict(id=idx,source=name,dimension=n,degree=degree,listed=nroots,paper_aggregate=row)
    directory=Path('/tmp')/f'gl-input-{idx}';directory.mkdir(exist_ok=True)
    info['cht_eligible']=n<=10 and degree<=100 and nroots<=500
    info['rust_eligible']=nroots<=10000
    (out/f'{idx}-meta.json').write_text(json.dumps(info))
    if not info['rust_eligible']: continue
    data=readgit('/tmp/data','HEAD','data/'+name+'.json')
    assert len(data['fiber'])==nroots
    file=directory/'input.json'
    file.write_text(json.dumps(data))
    for exe,mode,limit in [('algpath','arb',55),('algpath','reckless',55),('counted','arb',55)]:
        run(['dist/'+exe,'--jobs','1','--stats','--hide-solutions','--arithmetic',mode,str(file)],
            f'{idx}-{exe}-{mode}.log',limit)
    if not info['cht_eligible']: continue
    convert(data,directory)
    for mode in ['track','post1','post2']:
        run(['julia','--project=.','--threads='+('2' if mode=='post2' else '1'),'--heap-size-hint=3G',
             'paper_bench/path.jl',str(directory),mode,'90'],f'{idx}-{mode}.log',260,mode=='post2')
