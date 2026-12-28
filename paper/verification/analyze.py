"""Check raw tables independently of archive.py and combine the two timed rounds."""
import csv, io, json, hashlib, zipfile, statistics, sys, collections
from pathlib import Path
from statistics import median
base = Path(__file__).resolve().parent
src = base.parent / "benchmark"
run = base.parent.parent
def records(s):
    return csv.DictReader(io.StringIO(s.decode()), delimiter="\t")
def k(x):
    return (x['system'],int(x['root']),x.get('mode',x.get('method')))
def family(s):
    if s.startswith('gl'):
        i=int(s[2:])
        return ('Univariate' if i<=6 else 'Bivariate' if i<=11 else 'Katsura' if i<=17
                else 'Sampled' if i in (24,25) else 'Newton')
    return {'dense':'Dense','kat':'Katsura','seed':'ED','lines':'Lines','wilk':'Wilkinson'}[next(y for y in ['dense','kat','seed','lines','wilk'] if s.startswith(y))]
main = {(r['system'],int(r['root'])):r for r in csv.DictReader((src/'results/paths.csv').open())}
files = {k(r):r for r in records((run/'replay/files.tsv').read_bytes())}
assert len(files)==6796 and len(main)==3398
original={}
for s in json.loads((src/'sources.json').read_text()):
    buf=(src/'tables'/(s['name']+'.zip')).read_bytes()
    assert hashlib.sha256(buf).hexdigest()==s['sha256']
    with zipfile.ZipFile(io.BytesIO(buf)) as z:
        for f in z.namelist():
            if not f.endswith('.paired.tsv'): continue
            for r in records(z.read(f)):
                if r['round']!='1' or r['method'] not in ('lazy','eager'): continue
                q=files[k(r)]
                assert q['job']==s['name'][6:] and q['sha256']==r['sha256']
                assert q['bytes']==r['witness_bytes'] and q['B']==r['B']
                assert k(r) not in original
                original[k(r)]=r
assert original.keys()==files.keys()
print('Checked',len(files),'digests against the original independent tables.')
def structure(tag, i, mode):
    p=run/'witness'/f'{tag}-{i}-{mode}.wit'
    assert hashlib.sha256(p.read_bytes()).hexdigest()==files[tag,i,mode]['sha256']
    with p.open() as f:
        n=int(next(f).split()[3])
        nodes=[next(f)]
        radii,cols,degrees=[],[],[]
        for line in f:
            v=line.split()
            assert v[0]=='T'
            for _ in range(int(v[2])): next(f)
            nodes.append(next(f))
            degrees.append(int(v[1]))
            radii.append(v[3:3+n])
            cols.append(sorted(tuple(v[k:k+n]) for k in range(4+n,len(v),n)))
            assert len(cols[-1])==int(v[3+n])
        return nodes, radii, cols, degrees
counts=collections.Counter()
for tag,i in main:
    a,b,c,d=structure(tag,i,'lazy')
    x,y,z,w=structure(tag,i,'eager')
    assert a==x and len(a)==int(main[tag,i]['B'])+1
    counts.update(dict(same_boundary_boxes=a==x,same_radii=b==y,same_columns=c==z,
                       same_degree=d==w,lazy_with_extra=sum(map(bool,c)),eager_with_extra=sum(map(bool,z))))
print(counts)
def summarize(label,rows):
    if not rows: return
    def sumv(key):
        return sum(float(r[key]) for r in rows)
    print(label,len(rows),sum(r['success'] for r in rows),int(sumv('B')),int(sumv('nodes')),
          int(sumv('bytes')),int(sumv('gzip')),round(sumv('gen'),3),round(sumv('load'),3),round(sumv('seconds'),3),
          round(sumv('alloc')/2**30,3), round(median(r['seconds']*1000/r['B'] for r in rows),4),
          round(sumv('seconds')*1000/sumv('B'),4),round(max(r['q'] for r in rows),8),
          sum(r['endpoint']=='equal' for r in rows),sum(r['jit']>0 for r in rows))
out={}
for f in sorted(base.glob("replay-*.zip")):
    label=f.stem[7:]
    provenance=json.loads(f.with_suffix('.json').read_text())
    assert hashlib.sha256(f.read_bytes()).hexdigest()==provenance['digest']
    with zipfile.ZipFile(f) as z:
        assert z.read('revision').decode().strip()==provenance['head']
        if 'files.tsv' not in z.namelist():
            print(f.stem,'no data'); continue
        cpu=next(x.split(':',1)[-1].strip() for x in z.read('cpu.txt').decode().splitlines() if x.startswith('Model name:'))
        batch={k(r):r for r in records(z.read('files.tsv'))}
        assert batch.keys()=={key for key,v in files.items() if v['job']==label}
        for key,v in batch.items():
            assert files[key]['sha256']==v['sha256']
            assert files[key]['bytes']==v['bytes']
        rounds=collections.defaultdict(dict)
        for t in z.namelist():
            if not t.endswith('.tsv') or t=='files.tsv':continue
            for r in records(z.read(t)):
                if r['round']=='0': continue
                assert k(r) in batch and r['round'] not in rounds[k(r)]
                rounds[k(r)][r['round']]=r
        if rounds.keys()!=batch.keys():print(f.stem, 'incomplete',len(rounds),len(batch))
        for key, reps in rounds.items():
            if len(reps)<2:continue
            a,b=reps['1'],reps['2']
            w=batch[key]
            assert key not in out and int(a['pos'])+int(b['pos'])==3
            for field in ('status','B','nodes','links','failed_tube','endpoint'):
                assert a[field]==b[field],(key,field,a,b)
            success=a['status']=='success'
            if success:
                assert a['B']==w['B'] and a['nodes']==w['nodes'] and int(a['links'])==int(w['B'])-1
                assert max(float(a['q']),float(b['q']))<1
            else:print('FAILED',key,a['status'],a['failed_tube'])
            m=main[key[:2]]
            out[key]=dict(**w,family=family(key[0]),cpu=cpu,same_cpu_model=(cpu==m['cpu']),
                gen=float(m[key[2]+'_cert_s']),success=success,status=a['status'],failed_tube=a['failed_tube'],
                verified_links=a['links'],endpoint=a['endpoint'],q=max(float(a['q']),float(b['q'])),
                **{v:median(float(x[v]) for x in (a,b)) for v in ['load','seconds','alloc','load_alloc','gc','jit']},
                t1=float(a['seconds']),t2=float(b['seconds']))
            out[key]['B']=int(w['B'])
print('Files:',len(out),'CPUs:',collections.Counter(r['cpu'] for r in out.values()))
if out:
    with (base/'per_file.csv').open('w') as f:
        w=csv.DictWriter(f,list(next(iter(out.values()))))
        w.writeheader()
        w.writerows(out.values())
    print('Mode paths verified tubes nodes bytes gzip generation load replay allocGiB median_ms/B pooled_ms/B maxq equal jit_paths')
    for mode in ['lazy','eager']:
        rows=[v for k,v in out.items() if k[2]==mode]
        summarize(mode,rows)
        for fam in sorted(set(v['family'] for v in rows)):
            summarize(fam,[v for v in rows if v['family']==fam])
        for name in ['t1','t2']:
            print(mode,name,sum(v[name] for v in rows))
        print('endpoints',collections.Counter(v['endpoint'] for v in rows))
    pairs=[(v,out[t,i,'eager']) for (t,i,m),v in out.items() if m=='lazy' and (t,i,'eager') in out]
    print('lazy quicker',sum(a['seconds']<b['seconds'] for a,b in pairs),'of',len(pairs))
    print('equal stored nodes',sum(a['nodes']==b['nodes'] for a,b in pairs))
if '--complete' in sys.argv: assert files.keys()==out.keys()
