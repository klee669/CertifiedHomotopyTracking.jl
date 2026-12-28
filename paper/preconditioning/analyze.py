"""Offline checks and paired summaries for the Section 5.5 preconditioning study."""
import csv, hashlib, json, sys, zipfile
from fractions import Fraction
from statistics import median
from pathlib import Path

HERE = Path(__file__).resolve().parent
POL = ("fixed","linear","quadratic","adaptive")
CASES = ("gl2-1","wilk20-12","gl9-1","dense4d3-1","dense5d3-1","gl36-1","gl37-1",
         "kat6-1","kat7-1","lines27-green-1-1","seed4-m5-1","seed4-m7-1")
LABELS = dict(zip(CASES,("Dense d=20","Wilkinson d=20 root 12","Dense n=2 d=5",
    "Dense n=4 d=3","Dense n=5 d=3","Newton n=4 d=3","Newton n=6 d=3",
    "Katsura 6b","Katsura 7","27 lines (first)","ED seed 4 m=5","ED seed 4 m=7")))
def save(name,rows):
    if not rows: return
    with (HERE/name).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
def records(z,member):
    return list(csv.DictReader(z.read(member).decode().splitlines(),delimiter="\t"))
def tick(s):
    return Fraction(s.replace("//","/"))
def validate_edges(es,success):
    a=Fraction()
    for v in es:
        l,r=tick(v["a"]),tick(v["b"])
        assert l==a and l<r<=1
        if int(v["accepted"]):
            assert v["radii"]
            a=r
    assert (a==1)==success
def same_grid(es):
    return [(e["a"],e["b"]) for e in es]
def sample(z,case,cpu,record):
    measurements=records(z,case+".tsv")
    checks={r["policy"]:r for r in records(z,case+".check")}
    assert len(measurements)==32
    assert z.read(case+".adaptive.wit")== (HERE/"frozen"/(case+"-adaptive.wit")).read_bytes()
    common=dict(case=case,problem=LABELS[case],cpu=cpu)
    ref=records(z,case+".path.adaptive.edges")
    assert ref==records(z,case+".frozen.adaptive.edges")
    ids=("N","B","T","R","C","D","depth","links","cubic","kept","rescued")
    matched={}
    for mode in ("frozen","path"):
        for k,p in enumerate(POL):
            es=records(z,f"{case}.{mode}.{p}.edges")
            if mode=="frozen":
                assert same_grid(es)==same_grid(ref)
                matched[p]=es
            rows=[r for r in measurements if r["policy"]==p and r["mode"]==mode]
            assert sorted(int(r["round"]) for r in rows)==[1,2,3,4]
            assert sorted(int(r["position"]) for r in rows)==[1,2,3,4]
            assert len({tuple(r[x] for x in ("status",*ids)) for r in rows})==1
            v={x:int(rows[0][x]) for x in ids}
            status=rows[0]["status"]
            assert len(es)==v["T"]==v["B"]+v["R"]
            assert sum(int(e["accepted"]) for e in es)==v["B"]
            assert all(int(e["degree"]) in ((k,) if k<3 else (2,3)) for e in es)
            assert sum(int(e["degree"])==3 and e["accepted"]=="1" for e in es)==v["cubic"]
            if p=="adaptive":
                for x in ("N","B","T"):
                    assert v[x]==int(record[x])
                if mode=="path":
                    for x in ("C","D","links","depth"):
                        assert v[x]==int(record[x])
            check=None
            if mode=="frozen":
                assert v["kept"]==sum(e["accepted"]==u["accepted"]=="1" for u,e in zip(ref,es))
                assert v["kept"]+v["rescued"]==v["B"]
                complete=v["kept"]==int(record["B"])
            else:
                complete=status=="success"
                validate_edges(es,complete)
                if complete:
                    check=checks[p]
                    if check["status"]=="success":
                        assert int(check["links"])==v["links"]==v["B"]-1
                        assert int(check["tubes"])==v["B"] and float(check["max_q"])<1
                    else: print("REPLAY:",case,p,check)
            ms=[1000*float(r["s"]) for r in rows]
            data.append(dict(**common,mode=mode,policy=p,status=status,complete=int(complete),**v,
                 ms=round(median(ms),5),min_ms=round(min(ms),5),max_ms=round(max(ms),5),
                 max_jit_ms=round(1000*max(float(r["jit_s"]) for r in rows),5),
                 MiB=round(median(int(r["bytes"]) for r in rows)/2**20,4),
                 replay=check["status"] if check else "",same_end=check["same_end"] if check else "",
                 worst_q=check["max_q"] if check else ""))
            for r in rows:
                raw.append(dict(**common,**r))
    for j,e in enumerate(ref):
        assert matched["quadratic"][j]["accepted"]==str(int(e["degree"]=="2" and e["accepted"]=="1"))
        fixed.append(dict(case=case,index=j+1,a=e["a"],b=e["b"],**{p:matched[p][j]["accepted"] for p in POL},
                          fallback=int(e["degree"]=="3")))
    print(case,*[f"{v['policy']} {v['status']} {v['B']}+{v['R']} {v['ms']:.1f}ms" for v in data[-4:]])
def aggregate(label,cases):
    if not cases: return
    for mode in ("frozen","path"):
        for p in POL:
            chosen=[v for v in data if v["case"] in cases and v["mode"]==mode and v["policy"]==p]
            counts=["B","R","T","cubic"]+(["kept","rescued"] if mode=="frozen" else ["C","D","links"])
            r=dict(group=label,mode=mode,policy=p,n=len(cases),complete=sum(v["complete"] for v in chosen))
            r.update({x:sum(v[x] for v in chosen) for x in counts})
            r["sum_median_s"]=round(sum(v["ms"] for v in chosen)/1000,6)
            r["sum_MiB"]=round(sum(v["MiB"] for v in chosen),2)
            r["verified"]=sum(v["replay"]=="success" and v["same_end"]=="true" for v in chosen)
            print(label,mode,p,*[f"{x}={r[x]}" for x in ("complete",*counts,"sum_median_s","verified")])
            (grid if mode=="frozen" else paths).append(r)

data,raw,fixed,grid,paths=[],[],[],[],[]
reference={r["case"]:r for r in csv.DictReader((HERE/"baseline.csv").open())}
downloads=json.loads((HERE/"downloads.json").read_bytes())
processed=set()
for name,meta in downloads.items():
    file=HERE/(name+".zip")
    assert "sha256:"+hashlib.sha256(file.read_bytes()).hexdigest()==meta["digest"]
    with zipfile.ZipFile(file) as z:
        assert z.read("revision").decode().strip()==meta["commit"]
        cpu=next(s.split(":",1)[1].strip() for s in z.read("cpu.txt").decode().splitlines() if "Model name:" in s)
        for case in CASES:
            if case+".check" not in z.namelist():continue
            assert case not in processed
            sample(z,case,cpu,reference[case])
            processed.add(case)
if "--complete" in sys.argv:
    assert set(CASES)==processed and len(fixed)==424
    assert sum(int(v["adaptive"]) for v in fixed)==245
    assert sum(int(v["quadratic"]) for v in fixed)==224
save("results.csv",data)
save("timings.csv",raw)
save("candidates.csv",fixed)
common={case for case in processed if all(v["complete"] for v in data if v["mode"]=="path" and v["case"]==case)}
aggregate("all_attempts",processed)
aggregate("non_ED",processed.difference(CASES[-2:]))
aggregate("ED",processed.intersection(CASES[-2:]))
if common!=processed.difference(CASES[-2:]):aggregate("paired_success",common)
save("frozen_totals.csv",grid)
save("path_totals.csv",paths)
def write_table(rows):
    def by_case(v):return CASES.index(v["case"]), POL.index(v["policy"])
    table=[]
    for r in sorted(rows,key=by_case):
        if r["mode"]!="path":continue
        f=next(x for x in rows if x["case"]==r["case"] and x["mode"]=="frozen" and x["policy"]==r["policy"])
        b=int(reference[r["case"]]["B"])
        table.append(dict(problem=r["problem"],policy=r["policy"],N=r["N"],fixed_intervals=f["T"],
            originally_accepted=b,retained=f["kept"],recovered=f["rescued"],frozen_rejected=f["R"],
            frozen_ms=f["ms"],path_status=r["status"],full_tubes=r["B"] if r["complete"] else "",
            prefix_tubes_if_failed="" if r["complete"] else r["B"],rejected=r["R"],attempts=r["T"],
            splits=r["D"],depth=r["depth"],path_ms=r["ms"] if r["complete"] else "",
            failure_ms="" if r["complete"] else r["ms"],replay=r["replay"],same_endpoint=r["same_end"]))
    save("comparison.csv",table)
write_table(data)
print("Processed:",len(processed),"paths. Missing:",set(CASES)-processed)
