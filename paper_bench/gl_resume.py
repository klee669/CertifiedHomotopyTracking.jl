"""Recover completed roots, emit missing-only jobs, and aggregate full fibers."""
import json
import os
import re
import subprocess as sp
import sys
from pathlib import Path

P = Path("results")
P.mkdir(exist_ok=True)
C = json.loads(Path("paper_bench/gl26_cache.json").read_text())
K = lambda i, m, k: f"{i}/{m}/{k}"


def records(text, i, m, ledger, echoed=False):
    for line in text.splitlines():
        if echoed:
            q = re.search(rf" gl{i} post ((?:DONE|ERROR|PHASE_NS) .*?)$", line)
            if not q:
                continue
            line = q[1]
        s = line.split()
        if m=="post" and s[:1]==["PHASE_NS"]:
            _,k,hc,cert=map(str,s)
            if int(k)==0:
                continue
            key=K(i,m,int(k))
            assert key in ledger and min(int(hc),int(cert))>=0, key
            phases=[int(hc),int(cert)]
            assert not ledger[key][3:] or ledger[key][3:]==phases, key
            ledger[key][3:]=phases
            continue
        if len(s) < 3 or s[0] not in ("DONE", "ERROR") or not s[1].isdigit() or int(s[1]) == 0:
            continue
        k = int(s[1])
        assert 1 <= k <= C[str(i)]["n"]
        if s[0] == "ERROR":
            value = [False, None, None]
        else:
            assert len(s) == (11 if m == "post" else 9) and s[2] in ("true", "false")
            value = [s[2] == "true", int(s[3]), float(s[-2])]
        key = K(i, m, k)
        assert key not in ledger or ledger[key][:3] == value, key
        ledger.setdefault(key,value)


def prepare():
    L = {}
    for f in Path("archive").rglob("*.log"):
        if m := re.fullmatch(r"glgl(\d+)-post.log", f.name):
            records(f.read_text(), int(m[1]), "post", L)
        elif m := re.fullmatch(r"gl(\d+)-online.log", f.name):
            records(f.read_text(), int(m[1]), "online", L)
    cancelled=Path("cancelled25.log").read_text(errors="replace")
    records(cancelled, 25, "post", L, True)
    W = {}
    for i, c in C.items():
        if "whole" in c:
            W[i] = c["whole"]
        for k, (t, b, f) in c["roots"].items():
            L[K(i,"arb",k)] = [not f, b, t]
    for i in (17,25,26):
        d, = [json.loads(s) for s in Path(f"paper_bench/recovered/gl{i}-arb.log").read_text().splitlines() if s.startswith("{")]
        assert len(d["steplist"])+d["failures"] == C[str(i)]["n"]
        W[str(i)] = [d["time"],sum(d["steplist"]),d["failures"]]
    tasks = []
    for i,c in C.items():
        n = c["n"]
        for mode in ("post","online","arb"):
            if i=="25" and mode=="post" and "gl25 post DONE" not in cancelled and K(i,mode,1) not in L:
                print("HOLD GL25 post: cancelled-job ledger unavailable",flush=True)
                continue
            if mode == "arb" and i in W:
                continue
            ks = [k for k in range(1,n+1) if K(i,mode,k) not in L]
            if not ks:
                continue
            # Keep difficult rows bounded: the same one-path and memory guards remain.
            size = max(24,(len(ks)+3)//4) if mode!="arb" else len(ks)
            for off in range(0,len(ks),size):
                tag=f"gl{i}-{mode}-{off}"
                (P/f"{tag}.txt").write_text(",".join(map(str,ks[off:off+size])))
                tasks.append(dict(row=i,mode=mode,tag=tag))
    (P/"ledger.json").write_text(json.dumps(L))
    (P/"whole.json").write_text(json.dumps(W))
    summarize(L,W)
    with open(os.environ["GITHUB_OUTPUT"],"a") as f:
        print("matrix="+json.dumps({"include":tasks},separators=(",",":")),file=f)


def summarize(L,W):
    lines=["GL\tmethod\tcertified\trecorded\texpected\taccepted_tubes_or_steps\tseconds\tseconds_excluding_HC\tphase_roots"]
    for i,c in C.items():
        n=c["n"]
        for m in ("post","online","arb"):
            cert_seconds=coverage="NA"
            if m=="arb" and i in W:
                t,b,f=W[i]; ok=n-f; count=n
            else:
                vs=[L[K(i,m,k)] for k in range(1,n+1) if K(i,m,k) in L]
                count=len(vs);ok=sum(v[0] for v in vs)
                b=sum(v[1] for v in vs if v[1] is not None) if count==n and all(v[1] is not None for v in vs) else "NA"
                t=sum(v[2] for v in vs) if count==n and all(v[2] is not None for v in vs) else "NA"
                if m=="post":
                    coverage=sum(len(v)==5 for v in vs)
                    if coverage==n:
                        cert_seconds=sum(v[4] for v in vs)/1e9
            lines.append("\t".join(map(str,(i,m,ok,count,n,b,t,cert_seconds,coverage))))
    (P/"comparison.tsv").write_text("\n".join(lines)+"\n")
    print("\n".join(lines),flush=True)


if __name__=="__main__":
    if sys.argv[1]=="prepare":
        prepare()
    else:
        L=json.loads((P/"ledger.json").read_text())
        for f in Path("fresh").glob("*/*.log"):
            if m:=re.fullmatch(r"glgl(\d+)-(post|online).log",f.name):
                records(f.read_text(),m[1],m[2],L)
            elif m:=re.fullmatch(r"gl(\d+)-arb.log",f.name):
                for s in f.read_text().splitlines():
                    if s.startswith("ROOT "):
                        _,k,data=s.split(" ",2);d=json.loads(data); key=K(m[1],"arb",k)
                        assert key not in L
                        L[key]=[not d["failures"],sum(d["steplist"]),d["time"]]
        summarize(L,json.loads((P/"whole.json").read_text()))
        (P/"ledger.json").write_text(json.dumps(L))
