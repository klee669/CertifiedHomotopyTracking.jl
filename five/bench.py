"""Six camera transports with algpath only. No Julia packages, no CHT execution."""
import itertools, json, re, subprocess, sys, time, traceback
from fractions import Fraction
from pathlib import Path

edges = list(itertools.combinations(range(4), 2))
keys = [letter+str(i)+str(j) for letter in "xy" for j in (1,2) for i in range(1,6)]
rows = []
for line in Path(__file__).with_name('input.txt').read_text().splitlines():
    numbers = list(map(float, line.split()))
    rows.append([complex(x,y) for x,y in zip(numbers[::2],numbers[1::2])])
vertices, original = rows[:4], rows[4:]
assert len(keys)==20 and len(original)==20 and all(len(p)==20 for p in vertices)
assert all(len(q)==3 for q in original)

# The same bilinear dot/cross circuit as the symbolic camera model, without
# complex conjugation. All variables were symbolic-real before specialization.
class Expr(str):
    def __add__(a,b): return Expr(f"({a} + {b})")
    def __sub__(a,b): return Expr(f"({a} - {b})")
    def __mul__(a,b): return Expr(f"({a} * {b})")
    def __radd__(a,b): return Expr(f"({b} + {a})")
    def __rmul__(a,b): return Expr(f"({b} * {a})")
    def __rsub__(a,b): return Expr(f"({b} - {a})")
    def __pow__(a,b): return Expr(f"({a}^{b})")

def dot(v,w):
    return v[0]*w[0]+v[1]*w[1]+v[2]*w[2]

def cross(v,w):
    return [v[j]*w[k]-v[k]*w[j] for j,k in [(1,2),(2,0),(0,1)]]

def system(z,p):
    X,Y,Z=z
    x=[(p[i],p[i+5],1) for i in range(5)]
    y=[(p[i+10],p[i+15],1) for i in range(5)]
    def R(v):
        return [dot(r,v) for r in (
          (1+X**2-Y**2-Z**2,2*(X*Y+Z),2*(X*Z-Y)),
          (2*(X*Y-Z),1-X**2+Y**2-Z**2,2*(Y*Z+X)),
          (2*(X*Z+Y),2*(Y*Z-X),1-X**2-Y**2+Z**2))]
    a,b=x[:2]
    A,B=y[:2]
    return [dot(cross(a,R(A)),x[i])*dot(b,R(cross(B,y[i]))) -
            dot(a,R(cross(A,y[i])))*dot(cross(b,R(B)),x[i]) for i in range(2,5)]

equations = system(list(map(Expr,"XYZ")),list(map(Expr,keys)))
def number(c):
    return f"({Fraction(c.real)}) + ({Fraction(c.imag)})*I"

def problem(i,j,roots):
    return dict(system=equations,variables=list("XYZ"),parameters=keys,
                path=[[number(z) for z in vertices[k]] for k in (i,j)],
                fiber=[[number(z) for z in r] for r in roots])

def norm(v):
    return max(map(abs,v))

def dist(a,b):
    return norm([u-v for u,v in zip(a,b)])/max(1,norm(a),norm(b))

def det(a):
    return dot(a[0],cross(a[1],a[2]))

def refine(z,p):
    # Numerical labels/next-start proposals only. Each next fiber is certified
    # by algpath again. This matching step is not an enclosure proof.
    for _ in range(6):
        f=system(z,p)
        columns=[]
        for k in range(3):
            # Centered five-point formula is exact for quartics in exact arithmetic.
            h=0.01*max(1,abs(z[k]))
            def col(s):
                w=z.copy()
                w[k]+=s*h
                return system(w,p)
            columns.append([(a-8*b+8*c-d)/(12*h) for a,b,c,d in
                            zip(col(-2),col(-1),col(1),col(2))])
        delta=[det(columns[:k]+[f]+columns[k+1:])/det(columns) for k in range(3)]
        z=[x-dx for x,dx in zip(z,delta)]
        if norm(delta)<1e-13*max(1,norm(z)): break
    assert norm(system(z,p)) < 1e-9*max(1,norm(z))**4
    return z

def endpoint(line):
    payload,chart = re.fullmatch(r"\[(.*)\]\s*(?:\(chart (\d+)\))?",line.strip()).groups()
    def value(s):
        return float(s.strip('[] ').split(' +/-')[0])
    z=[complex(*map(value,pair.split(' + I*'))) for pair in payload.split(', ')]
    assert len(z)==3
    z.insert(int(chart or 0),1+0j)
    return [x/z[0] for x in z[1:]]

def labels(actual,ref):
    ds=[sorted((dist(x,y),k+1) for k,y in enumerate(ref)) for x in actual]
    perm=[d[0][1] for d in ds]
    err=max(d[0][0] for d in ds)
    gap=min(d[1][0] for d in ds)
    assert sorted(perm)==list(range(1,21)) and err < 1e-7 and gap>100*err, (perm,err,gap)
    return perm,err,gap

def run(binary,mode,out):
    begin=time.monotonic()
    fibers={0:[refine(z,vertices[0]) for z in original]}
    assert max(map(dist,original,fibers[0])) < 1e-5
    labels(fibers[0],fibers[0])
    generators=[]
    records=[]
    for i,j in edges:
        tag=f"{mode}-{i+1}{j+1}"
        data=out/(tag+'.json')
        data.write_text(json.dumps(problem(i,j,fibers[i])))
        cmd=[binary,'--jobs','1','--arithmetic','arb','--stats','--disable-solutions',
             '--fiber-pairwise-disjoint']
        if mode=='on': cmd+=['--homogenize']
        print("START",tag,flush=True)
        start=time.monotonic()
        log=out/(tag+'.log')
        with log.open("w") as f:
            child=subprocess.run(cmd+[str(data)],stdout=f,stderr=subprocess.STDOUT,timeout=1800)
        wall=time.monotonic()-start
        lines=log.read_text().splitlines()
        if child.returncode:
            print(log.read_text()[-1500:])
            child.check_returncode()
        stats,=[json.loads(l) for l in lines if l.startswith('{"failures":')]
        steps=stats['steplist']
        assert stats["failures"]==0 and len(steps)==20, stats
        raw=[endpoint(l) for l in lines if l.startswith('[') and ' + I*' in l]
        assert len(raw)==20, lines[-2:]
        refined=[refine(x,vertices[j]) for x in raw]
        correction=max(map(dist,raw,refined))
        if i==0: fibers[j]=refined
        perm,err,gap=labels(refined,fibers[j])
        if i>0: generators.append(perm)
        row=dict(tag=tag,steps=sum(steps),first=steps[0],track=stats['time'],
                 prep_track=stats['overheadtime'],cli=wall,bits=max(stats['maxpreclist']),
                 correction=correction,match=err,next=gap,permutation=perm)
        records.append(row)
        print("DONE",row,flush=True)
        with (out/(mode+'.jsonl')).open('a') as f:
            print(json.dumps(row),file=f)
    total=time.monotonic()-begin
    result=dict(mode=mode,seconds=total,generators=generators,
                **{k:sum(row[k] for row in records) for k in ('steps','track','prep_track','cli')})
    print("RESULT",result,flush=True)
    (out/(mode+'.summary')).write_text(json.dumps(result)+'\n')
    return result

if __name__=="__main__":
    if len(sys.argv)==1:
        roots=[refine(z,vertices[0]) for z in original]
        assert max(map(dist,original,roots)) < 1e-5
        print("20 starts, largest correction, least separation",max(map(dist,original,roots)),labels(roots,roots)[2])
        sys.exit()
    out=Path('report')
    out.mkdir(exist_ok=True)
    good=[]
    for mode in ('off','on'):
        try:
            good.append(run(sys.argv[1],mode,out))
        except Exception:
            traceback.print_exc()
    assert len(good)==2 and good[0]["generators"]==good[1]["generators"]
