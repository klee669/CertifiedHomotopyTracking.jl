"""Read fixed-trace Linux outputs. No CHT code or execution of downloaded data."""
from collections import deque
from bisect import bisect_left
from fractions import Fraction
from pathlib import Path
from statistics import median
import csv
import hashlib
import itertools
import math
import sys
import zipfile

HERE = Path(__file__).resolve().parent
MODES = ("consecutive", "whole", "adaptive")
CASES = (
    "gl2-1", "wilk20-12", "gl9-1", "dense4d3-1", "dense5d3-1", "gl36-1",
    "gl37-1", "kat6-1", "kat7-1", "lines27-green-1-1", "seed4-m5-1", "seed4-m7-1",
)
LABELS = dict(zip(CASES,(
    "Dense univariate d=20", "Wilkinson d=20 root 12", "Dense n=2 d=5",
    "Dense n=4 d=3", "Dense n=5 d=3", "Newton n=4 d=3", "Newton n=6 d=3",
    "Katsura 6b", "Katsura 7", "27 lines (first)", "ED seed 4 m=5", "ED seed 4 m=7",
)))
KEYS = ["N", "B", "T", "C", "D", "W", "depth", "links"]

def tsv(data):
    return list(csv.DictReader(data.splitlines(), delimiter="\t"))

def previous_hash(row):
    if "sha256" in row:
        return row["sha256"]
    table=HERE.parent/"benchmark"/"tables"/(row["shard"]+".zip")
    with zipfile.ZipFile(table) as z:
        rows=tsv(z.read(row["system"]+".paired.tsv").decode())
    value,=[r["sha256"] for r in rows if r["root"]==row["root"] and
            r["round"]=="1" and r["method"]=="lazy"]
    return value

def simulate(graph, mesh, mode, counts, times):
    """Replay decisions on original nodes using only saved pair outcomes."""
    n,b,t,c,d,w,_,_=counts
    probes=[]
    boundaries=[0]
    def attempt(i,j):
        probes.append((i,j))
        ok = j in graph[i]
        if ok or j==i+1:
            assert boundaries[-1]==i
            boundaries.append(j)
        return ok
    def divide(i,j):
        if not attempt(i,j) and j>i+1:
            k=min(range(i+1,j),key=lambda k:abs(2*mesh[k]-mesh[i]-mesh[j]))
            divide(i,k)
            divide(k,j)
    if mode=="whole":
        divide(0,n)
    elif mode=="consecutive":
        for i in range(n):
            attempt(i,i+1)
    else:
        h=Fraction(0.1)
        i=0
        while i<n:
            target=min(mesh[i]+h,mesh[n])
            j=bisect_left(mesh,target)
            if j>i+1 and target-mesh[j-1]<=mesh[j]-target:
                j-=1
            step=mesh[j]-mesh[i]
            if attempt(i,j):
                h=2*step
            elif j>i+1:
                h=min(step/2,mesh[j-1]-mesh[i])
                continue
            else:
                h=step
            i=j
    assert [mesh[i] for i in boundaries]==[x for x in times if x in mesh]
    assert len(boundaries)-1+d==b and len(probes)+2*d==t
    assert len({v for e in probes for v in e})+d==c
    assert sum(j>i+1 and j not in graph[i] for i,j in probes)==w

def dag(files, name, mesh, results):
    n=len(mesh)-1
    edges = tsv(files[name+".edges.tsv"])
    summary, = tsv(files[name+".dag.tsv"])
    graph = [[] for _ in range(n+1)]
    pairs = set()
    for e in edges:
        i,j,ok = map(int,(e["i"],e["j"],e["accepted"]))
        assert 0 <= i < j <= n and ok in (0,1)
        pairs.add((i,j))
        if ok:
            graph[i].append(j)
    assert len(edges) == len(pairs) == n*(n+1)//2 == int(summary["pairs"])
    assert sum(map(len,graph)) == int(summary["passed"])
    for mode,counts,times in results:
        simulate(graph,mesh,mode,counts,times)
    summary["nonprefix_rows"]=sum(bool(row) and max(row)>i+len(row)
                                  for i,row in enumerate(graph))
    last=[max(row,default=i) for i,row in enumerate(graph)]
    summary["decreasing_pairs"]=sum(i>j for i,j in zip(last,last[1:]))
    # Diagnostic only: this has access to the complete table, not free search.
    route=[0]
    while route[-1]<n and last[route[-1]]>route[-1]:
        route.append(last[route[-1]])
    summary["farthest_B"]=len(route)-1 if route[-1]==n else "unreachable"
    summary["farthest_path"]=",".join(map(str,route))
    queue = deque([0])
    distance = {0:0}
    while queue:
        i = queue.popleft()
        for j in graph[i]:
            if j not in distance:
                distance[j] = distance[i]+1
                queue.append(j)
    if n in distance:
        v = list(map(int,summary["path"].split(",")))
        assert v[0]==0 and v[-1]==n and all(j in graph[i] for i,j in zip(v,v[1:]))
        assert distance[n] == int(summary["minimum"]) == len(v)-1
        if summary["decreasing_pairs"]==0:
            assert summary["farthest_B"]==distance[n]
    else:
        assert summary["minimum"]=="unreachable"
    return summary

def witness(data, b):
    lines = data.splitlines()
    assert lines[0].split()[:3] == ["CHT-ROUCHE","2","boundaries"]
    assert int(lines[0].split()[-1])==b and len(lines)==2*b+2
    nodes = lines[1::2]
    times = [Fraction(int(v.split()[1]),int(v.split()[2])) for v in nodes]
    assert times[0]==0 and times[-1]==1 and all(i<j for i,j in zip(times,times[1:]))
    assert all(v.startswith("N ") for v in nodes)
    assert all(v.startswith("T ") for v in lines[2::2])
    return (nodes[0],nodes[-1]),times

def audit(files, name, baseline):
    rows = tsv(files[name+".tsv"])
    trace = files[name+".trace"].splitlines()
    n = int(trace[0].split()[0])
    mesh = [1-Fraction(float(z.split()[0])) for z in trace[1:]]
    assert len(mesh)==n+1 and mesh[0]==0 and mesh[-1]==1
    assert len(rows)==21
    measured = [r for r in rows if r["round"]!="0"]
    assert {tuple(r["mode"] for r in measured if int(r["round"])==j)
            for j in range(1,7)} == set(itertools.permutations(MODES))
    endpoints, out, saved = set(), [], []
    for mode in MODES:
        rr = [r for r in measured if r["mode"]==mode]
        counts, = {tuple(int(r[k]) for k in KEYS) for r in rr}
        N,B,T,C,D,W,depth,links = counts
        assert N==n and T==B+D+W and links==B-1 and C>=B+1
        if mode=="consecutive":
            assert B==N+D and C==N+1+D and W==0
        if mode=="whole":
            assert T==2*B-1 and C==B+1
        if mode=="adaptive":
            assert C<=4*B-3*D-2 and T<=4*B-2*D-3
            if counts != tuple(int(baseline[k]) for k in KEYS):
                print("Different from previous run:",name,counts,[baseline[k] for k in KEYS])
        data = files[name+"-"+mode+".wit"]
        same_hash = ""
        if mode=="adaptive":
            same_hash=hashlib.sha256(data.encode()).hexdigest()==previous_hash(baseline)
            if not same_hash:
                print("Certificate differs from main experiment:",name)
        ends,times = witness(data,B)
        saved.append((mode,counts,times))
        endpoints.add(ends)
        assert len(set(times)-set(mesh))==D
        ms = [1000*float(r["s"]) for r in rr]
        out.append(dict(case=name, mode=mode, **dict(zip(KEYS,counts)), ms=median(ms),
            min_ms=min(ms), max_ms=max(ms), MiB=median(float(r["bytes"]) for r in rr)/2**20,
            jit_ms=max(1000*float(r["jit_s"]) for r in rr), witness_bytes=len(data),
            same_as_main=same_hash))
    best = {}
    if n<=36:
        best=dag(files,name,mesh,saved)
        if best["minimum"]!="unreachable":
            ends,times=witness(files[name+"-shortest.wit"],int(best["minimum"]))
            endpoints.add(ends)
            assert times==[mesh[int(i)] for i in best["path"].split(",")]
            assert all(x["D"] or x["B"]>=int(best["minimum"]) for x in out)
    assert len(endpoints)==1
    print(name,n," | ".join(f"{x['B']}/{x['T']}/{x['C']}/{x['D']} {x['ms']:.2f}ms" for x in out),
          "DAG",best.get("minimum","-"), "max JIT",max(x["jit_ms"] for x in out))
    return out, best

def write_table(filename,rows):
    if rows:
        with (HERE/filename).open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=rows[0].keys())
            w.writeheader()
            w.writerows(rows)

def compare(results, graphs):
    table=[]
    for name in CASES:
        arms={r["mode"]:r for r in results if r["case"]==name}
        if not arms:
            continue
        mini=next((g["minimum"] for g in graphs if g["case"]==name),"")
        row={"problem":LABELS[name],"N":arms["adaptive"]["N"],"grid_min":mini}
        for m in MODES:
            for k in ("B","T","C","D","W","ms","MiB","witness_bytes"):
                row[m+"_"+k]=round(arms[m][k],3)
        row["adaptive_over_consecutive"]=round(arms["adaptive"]["ms"]/arms["consecutive"]["ms"],4)
        row["adaptive_over_whole"]=round(arms["adaptive"]["ms"]/arms["whole"]["ms"],4)
        row["fastest"]=min(MODES,key=lambda m: arms[m]["ms"])
        table.append(row)
    write_table("comparison.csv",table)
    if table:
        for mode in ("consecutive","whole"):
            ratios=[r["adaptive_over_"+mode] for r in table]
            print("Adaptive vs",mode,"wins",sum(x<1 for x in ratios),
                "median ratio",median(ratios),"geomean",round(math.prod(ratios)**(1/len(ratios)),3))

if __name__=="__main__":
    path=HERE.parent/"benchmark/results/paths.csv"
    # Two Newton cases are auxiliary controls, not part of the main total.
    with (HERE/"reference.csv").open() as f:
        baseline={r["system"]+"-"+r["root"]:r for r in csv.DictReader(f)}
    if path.exists():
        with path.open() as f:
            baseline.update({r["system"]+"-"+r["root"]:r for r in csv.DictReader(f)})
        columns=["system","root","shard","cpu"]+KEYS
        write_table("reference.csv",[dict({k:baseline[name][k] for k in columns},
                                        sha256=previous_hash(baseline[name])) for name in CASES])
    import json
    archives=json.loads((HERE/"downloads.json").read_text())
    files={}
    for z in sorted(HERE.glob("coarsening-*.zip")):
        assert "sha256:"+hashlib.sha256(z.read_bytes()).hexdigest()==archives[z.stem]["digest"]
        with zipfile.ZipFile(z) as arch:
            retry=z.stem in ("coarsening-dense","coarsening-geometry")
            rev="b04374770476e54720bc23b7f15a361e6827cea6" if retry else "fdbb3ad0261ff929ea729dca59fc65745ce45cfe"
            assert arch.read("revision").decode().strip()==rev
            cpu=next(s.split(":",1)[1].strip() for s in arch.read("cpu.txt").decode().splitlines()
                     if s.startswith("Model name:"))
            print(z.stem,cpu)
            for path in arch.namelist():
                if path.endswith((".tsv",".trace",".wit")):
                    key=Path(path).name
                    assert key not in files
                    files[key]=arch.read(path).decode()
    results, graphs = [], []
    for name in CASES:
        if name+".tsv" not in files:
            print("Pending:",name)
            continue
        out, best = audit(files,name,baseline[name])
        results.extend(out)
        if best:
            graphs.append(dict(case=name,**best))
    write_table("summary.csv",results)
    write_table("shortest.csv",graphs)
    compare(results,graphs)
    for mode in MODES:
        rows=[r for r in results if r["mode"]==mode]
        print(mode, {k:round(sum(r[k] for r in rows),3)
                     for k in ("N","B","T","C","D","W","ms","MiB")})
    if "--complete" in sys.argv:
        assert len(results)==len(CASES)*len(MODES)
