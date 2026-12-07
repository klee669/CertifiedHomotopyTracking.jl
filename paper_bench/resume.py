"""No software wall-time limit. Checkpoints are monotone per (original row,mode)."""
import json, os, subprocess, sys, tempfile, time
from pathlib import Path
from inputs import convert,readgit

def git(*cmd,**kw):
    return subprocess.run(['git',*cmd],check=True,**kw)

def saved(text):
    done=set()
    for line in text.splitlines():
        f=line.split('\t')
        if len(f)>=8 and f[:2]==['ROW','measured'] and f[3] in ('true','false'):
            done.add(int(f[2]))
        elif len(f)>=4 and f[:2]==['ERROR','measured']:
            done.add(int(f[2]))
    return done

def main(idx,mode):
    names=readgit('/tmp/data','HEAD','tables/all/entries.json')['data_list']
    assert 1<=idx<=41 and idx not in (19,20)
    data=readgit('/tmp/data','HEAD','data/'+names[idx-1]+'.json')
    n=len(data['fiber'])
    if mode not in ('arb','reckless','counted'):
        assert idx in (1,2,3,4,5,6,9,10,11,15,16,17,24,25,26,27,28,29,30,31,36,37,38,39,40,41)
    shards=[[1,9,31,17,7],[2,10,32,18,8],[3,15,33,19,12],[4,16,34,20,13],[5,24,36,21,14],[6,27,39,22,35],[11,25,37,28,23],[30,40,41,26,38,29]]
    shard=next(s for s,ids in enumerate(shards) if idx in ids)
    prev=f'codex/gl-data-47826951958-{shard}'
    git('fetch','--depth=1','origin',prev)
    rust=mode in ('arb','reckless','counted')
    filename=f'{idx}-'+({'arb':'algpath-arb','reckless':'algpath-reckless','counted':'counted-arb'}.get(mode,mode))+'.log'
    pilot=git('show','FETCH_HEAD:results/'+filename,capture_output=True,text=True).stdout
    ref=f'codex/gl-continued-{idx}-{mode}'
    dst=Path('/tmp/ledger')
    exists=bool(git('ls-remote','--heads','origin','refs/heads/'+ref,capture_output=True).stdout)
    if exists:
        git('fetch','--depth=1','origin',ref)
    base='FETCH_HEAD' if exists else 'HEAD'
    git('worktree','add','--detach',str(dst),base)
    checkpoint=dst/'ledger'/filename
    checkpoint.parent.mkdir(exist_ok=True)
    if not exists:
        checkpoint.write_text(pilot)
    def publish():
        git('-C',str(dst),'add','-f',str(checkpoint))
        if subprocess.run(['git','-C',str(dst),'diff','--cached','--quiet']).returncode:
            git('-C',str(dst),'commit','-qm',f'Checkpoint {idx} {mode}')
            git('-C',str(dst),'push','-q','origin','HEAD:refs/heads/'+ref)
    old=checkpoint.read_text()
    if rust and not exists:
        stats=[json.loads(l) for l in pilot.splitlines() if l.startswith('{')]
        if stats and len(stats[-1]['steplist'])+stats[-1]['failures']==n and 'PROCESS 0 ' in pilot:
            print('Whole fiber already returned',n);return
    done=saved(old)
    if rust:
        done.update(int(l.split()[1]) for l in old.splitlines() if l.startswith('RUST_ROOT '))
    ids=sorted(set(range(1,n+1))-done)
    if not ids: print('All starts already returned',n);return
    print('RESUME',idx,mode,len(ids),'of',n,flush=True)
    core=sorted(os.sched_getaffinity(0))
    def physical(c):
        d=Path(f'/sys/devices/system/cpu/cpu{c}/topology')
        return tuple((d/k).read_text() for k in ('physical_package_id','core_id'))
    cpus=[core[0]]
    if mode=='post2':cpus.append(next(c for c in core if physical(c)!=physical(core[0])))
    pin=['taskset','-c',','.join(map(str,cpus))]
    with tempfile.TemporaryDirectory() as temp,checkpoint.open('a',buffering=1) as log:
        folder=Path(temp)
        print('RESUME_META',os.environ.get('GITHUB_RUN_ID'),cpus,idx,mode,n,file=log)
        if rust:
            # The original CLI provides stats only at end-of-fiber. Single-root
            # invocations allow durable per-root checkpoints. Do not report their
            # sum as a single compiled whole-fiber invocation.
            for i in ids:
                print('BEGIN',i,flush=True)
                f=folder/'input.json'
                f.write_text(json.dumps(dict(data,fiber=[data['fiber'][i-1]])))
                cmd=['dist/'+('counted' if mode=='counted' else 'algpath'),'--jobs','1','--stats','--hide-solutions','--arithmetic','arb' if mode=='counted' else mode,str(f)]
                p=subprocess.run(pin+cmd,capture_output=True,text=True)
                stats=[json.loads(l) for l in p.stdout.splitlines() if l.startswith('{')]
                if p.returncode or not stats or len(stats[-1]['steplist'])+stats[-1]['failures']!=1:
                    print('RUST_EXCEPTION',i,p.returncode,p.stderr[-300:],file=log);publish()
                    raise RuntimeError(f'no result for {i}')
                print('RUST_ROOT',i,json.dumps(stats[-1]),p.stderr.strip()[-60:],file=log)
                if i==ids[0] or time.monotonic()-last>60 or i==ids[-1]:
                    publish();last=time.monotonic()
        else:
            convert(data,folder)
            (folder/'pending.txt').write_text(''.join(f'{i}\n' for i in ids))
            cmd=['julia','--project=.','--threads='+('2' if mode=='post2' else '1'),'--heap-size-hint=3G','paper_bench/path.jl',temp,mode,'resume']
            p=subprocess.Popen(pin+cmd,stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
            for l in p.stdout:
                log.write(l)
                if l.strip()=='SYNC':
                    publish()
                    p.stdin.write('ok\n');p.stdin.flush()
            if p.wait():
                publish(); raise RuntimeError(f'Julia process exited {p.returncode}')
        publish()
    restored=checkpoint.read_text()
    keys=saved(restored) if not rust else {int(l.split()[1]) for l in restored.splitlines() if l.startswith('RUST_ROOT ')}
    assert keys==set(range(1,n+1)),(len(keys),n)

if __name__=='__main__': main(int(sys.argv[1]),sys.argv[2])
