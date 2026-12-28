"""Audit a paired density run. No Julia, no tracker, and no generated code."""
from bisect import bisect_right
import csv
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from statistics import median
import sys


def parse_node(record, dim):
    kind, n, d, r, *coords = record.split()
    assert kind == "N" and len(coords) == 4*dim and 0 < float(r) < float("inf")
    x = tuple(int(m, 16)*Q(2)**int(e) for m,e in zip(coords[::2], coords[1::2]))
    return Q(int(n),int(d)), x, Q(float(r))


def inspect_witness(filename, approved, all_hc, eager, dim):
    lines = iter(filename.read_text().splitlines())
    tag, version, mode, n, b = next(lines).split()
    assert (tag,version,int(n),int(b)) == ("CHT-ROUCHE","2",dim,len(approved))
    assert mode == ("allnodes" if eager else "boundaries")
    first = last = parse_node(next(lines),dim)
    seen = {first[0]}
    radii={}
    for (l,r,g) in approved:
        assert last[0] == l
        kind, degree, count, *rest = next(lines).split()
        assert kind == "T" and int(degree)==g
        assert all(0 < float(rad) < float("inf") for rad in rest[:dim])
        radii[(l,r)] = tuple(float(x) for x in rest[:dim])
        assert len(rest)==dim+1+int(rest[dim])*dim
        inner = [parse_node(next(lines),dim)[0] for i in range(int(count))]
        assert inner == ([t for t in all_hc if l<t<r] if eager else [])
        last = parse_node(next(lines),dim)
        assert last[0] == r
        seen.update(inner)
        seen.add(r)
    assert next(lines, None) is None and first[0]==0 and last[0]==1
    if eager:
        assert seen.issuperset(all_hc)
    return (first, last), radii


def inspect_mesh(path, hc, trials):
    accepted = []
    d = w = 0
    boundaries = set()
    for entry in path.read_text().split(";"):
        a,b,g,ok = entry.replace("//","/").split(":")
        l,r = Q(a),Q(b)
        assert 0<=l<r<=1 and ok in ("0","1")
        boundaries.update((l,r))
        if ok=="1":
            accepted.append((l,r,int(g)))
        elif hc[bisect_right(hc,l)] < r:
            w+=1
        else:
            d+=1
    assert (len(accepted),d,w,len(accepted)+d+w)==tuple(int(trials[k]) for k in ("B","D","W","T"))
    assert len(boundaries.difference(hc))==d
    assert (len(hc)+d if trials["policy"]=="eager" else len(boundaries))==int(trials["C"])
    return accepted


def check_case(file, refs):
    with file.open() as io:
        rows = list(csv.DictReader(io,delimiter="\t"))
    a=rows[0]
    name=a["tag"]
    k=int(a["k"])
    raw=file.with_suffix(".trace").read_bytes()
    assert len(rows)==8
    dim={"gl36":4,"seed4-m5":4,"dense5d4":5,"kat7":8}[name]
    assert all(len(line.split())==1+2*dim for line in raw.splitlines())
    assert all(z["status"]=="success" and z["trace_hash"]==sha256(raw).hexdigest() for z in rows)
    assert len({z["hc_s"] for z in rows})==1
    hc=[1-Q(float(z.split()[0])) for z in raw.splitlines()]
    assert hc[0]==0 and hc[-1]==1 and hc==sorted(set(hc))
    hc_ms=float(a["hc_s"])*1000
    result=dict(system=name,denom=k,N=len(hc)-1,hc_rejects=int(a["hc_rejected"]),
                hc_ms=round(hc_ms,4),maxstep=a["maxstep"])
    meshes, endpoints, times, radii = [], [], [], []
    for p in ("lazy","eager"):
        group=sorted((z for z in rows if z["policy"]==p),key=lambda z:int(z["rep"]))
        assert [int(z["rep"]) for z in group]==[1,2,3,4]
        assert sorted(int(z["pos"]) for z in group)==[1,1,2,2]
        mesh=file.with_name(file.stem+"-"+p+".mesh")
        digest=sha256(mesh.read_bytes()).hexdigest()
        for row in group:
            assert digest==row["mesh_hash"]
            assert int(row["N"])==int(row["hc_accepted"])==len(hc)-1
            assert int(row["B"])==int(row["links"])+1
        sample=group[0]
        for key in ("B","T","C","C_HC","D","W","M","depth","links","interior"):
            assert all(z[key]==sample[key] for z in group)
            result[p+"_"+key]=int(sample[key])
        approved=inspect_mesh(mesh,hc,sample)
        meshes.append(digest)
        ends, widths=inspect_witness(mesh.with_suffix(".wit"),approved,hc,p=="eager",dim)
        radii.append(widths)
        endpoints.append(ends)
        if k==0 and p=="lazy":
            refs[name]=ends
        # The 1/8 contraction box of each endpoint fits in the reference
        # isolating square, component by component. This is not a replay.
        for (_,x,r),(_,y,s) in zip(ends,refs[name]):
            assert all(abs(z-u)+r/8<s for z,u in zip(x,y))
        sec=[float(z["cert_s"])*1000 for z in group]
        times.append(sec)
        stats = dict(ms=median(sec),lo=min(sec),hi=max(sec),total_ms=hc_ms+median(sec),
                     MiB=median(int(z["bytes"])/2**20 for z in group),
                     gc_ms=median(1000*float(z["gc_s"]) for z in group),
                     max_jit_ms=max(1000*float(z["jit_s"]) for z in group))
        result.update({p+"_"+key:round(val,4) for key,val in stats.items()})
    common=radii[0].keys() & radii[1].keys()
    result.update(common_tubes=len(common),same_radii=sum(radii[0][i]==radii[1][i] for i in common),
                  same_mesh=int(meshes[0]==meshes[1]),same_endpoints=int(endpoints[0]==endpoints[1]),
                  ratio=round(median(times[1])/median(times[0]),4),
                  lazy_wins=sum(l<e for l,e in zip(*times)))
    return result


if __name__=="__main__":
    raw=Path(sys.argv[1])
    refs={}
    data=[]
    names=sorted({p.name.rsplit("-",1)[0] for p in raw.glob("*-0.tsv")})
    assert names or "--partial" in sys.argv
    for name in names:
        for k in [0,32,64,128,256,512]:
            f=raw/f"{name}-{k}.tsv"
            if not f.is_file() and "--partial" in sys.argv:
                continue
            result=check_case(f,refs)
            data.append(result)
            print(name,k,*(result[i] for i in ("N","hc_ms","lazy_B","lazy_T","lazy_D",
                  "lazy_W","lazy_C","eager_C","lazy_ms","eager_ms","ratio","lazy_wins",
                  "same_mesh","same_endpoints")))
    if "--partial" not in sys.argv:
        with (raw.parent/"density.tsv").open("w") as io:
            writer=csv.DictWriter(io,list(data[0]),delimiter="\t",lineterminator="\n")
            writer.writeheader()
            writer.writerows(data)
