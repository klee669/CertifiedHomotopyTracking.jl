"""Offline paired analysis. Standard library only. Does not import or run CHT."""
import csv
import hashlib
import io
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
METHODS = ("lazy", "eager", "jl_off", "jl_on", "arb_off", "arb_on")
COUNTS = "N B T C C_HC D W depth links bits hc_rejected".split()
POST = METHODS[:2]


def family(tag):
    if tag.startswith("gl"):
        n = int(tag[2:])
        return "GL1-6" if n <= 6 else "GL9-11" if n <= 11 else "GL15-17" if n <= 17 else "GL24-25" if n < 36 else "GL36-37"
    return next(v for k, v in {"dense": "Dense", "kat": "Katsura", "wilk": "Wilkinson",
                               "seed": "ED", "lines": "Lines27"}.items() if tag.startswith(k))


def save(file, rows):
    rows = list(rows)
    with (OUT / file).open("w", encoding="utf-8", newline="") as f:
        out = csv.DictWriter(f, fieldnames=rows[0].keys())
        out.writeheader()
        out.writerows(rows)


def plot_data(paths):
    plot = (HERE / "plot-template.tex").read_text()
    for metric in ("T", "C"):
        counts = Counter((r["B"], r[metric]) for r in paths)
        rows = (dict(B=b, ratio=n/b, paths=freq) for (b,n),freq in sorted(counts.items()))
        save(metric+".csv", rows)
        by_b = defaultdict(list)
        for b, n in sorted(counts):
            by_b[b].append(str(n))
        tikz = "\n".join(r"\countrow{%d}{%s}" % (b, ",".join(ns)) for b,ns in by_b.items())
        marker = "% OBSERVATIONS-" + metric
        assert plot.count(marker)==1
        plot = plot.replace(marker,tikz)
    (HERE/"output-sensitive-plot.tex").write_text(plot)


def read_sources():
    records, cpus, shards = defaultdict(dict), {}, {}
    sources = json.loads((HERE / "sources.json").read_text())
    assert len(sources) == len({x["name"] for x in sources}) == 24
    warmup = 0
    for src in sources:
        name = src["name"]
        assert src["run"] == (51599105699 if name == "table-ed1" else 51547636712)
        buf = (HERE / "tables" / (name + ".zip")).read_bytes()
        if len(buf) != src["size"] or hashlib.sha256(buf).hexdigest() != src["sha256"]:
            raise ValueError(name)
        with ZipFile(io.BytesIO(buf)) as z:
            assert z.read("revision").decode().strip() == src["revision"]
            cpu = next(s.split(":", 1)[1].strip() for s in z.read("cpu.txt").decode().splitlines()
                       if s.startswith("Model name:"))
            for member in z.infolist():
                if not member.filename.endswith(".paired.tsv"):
                    continue
                assert member.file_size < 8_000_000
                rows = csv.DictReader(io.StringIO(z.read(member).decode()), delimiter="\t")
                for r in rows:
                    tag, i, rep, mode = r["system"], int(r["root"]), int(r["round"]), r["method"]
                    assert tag + ".paired.tsv" == member.filename and tag != "gl26"
                    assert (tag in ("seed1-m3", "seed1-m5", "seed1-m7")) == (name == "table-ed1")
                    if rep == 0:
                        warmup += 1
                        continue
                    key = tag, i
                    assert shards.setdefault(key, name) == name
                    cpus[key] = cpu
                    assert (rep, mode) not in records[key] and r["status"] == "success"
                    records[key][rep, mode] = r
    expected = {p: set(range(1, 1 + n)) for p, n in json.loads((HERE / "starts.json").read_text()).items()}
    keys = {(t, i) for t, ids in expected.items() for i in ids}
    historical = {("gl16",i) for i in range(1,65)} | {("gl36",1),("gl37",1)}
    assert keys.isdisjoint(historical) and set(records) == keys | historical
    records = {k: records[k] for k in keys}
    assert len(expected) == 44 and len(records) == 3332
    print("Starts, archive warm-up rows excluded, CPU models:", len(records), warmup, len({cpus[k] for k in keys}))
    return records, cpus, shards


def paired(tag, i, records, cpu, shard):
    assert set(records) == {(rep, m) for rep in (1, 2) for m in METHODS}
    for rep in (1, 2):
        l, e = records[rep, "lazy"], records[rep, "eager"]
        assert all(l[k] == e[k] for k in ("hc_s", "hc_bytes", "hc_jit_s", "hc_rejected", "N"))
        assert l["endpoint"] == e["endpoint"] == "equal"
        assert all(records[rep, m]["endpoint"] == "overlap" for m in METHODS[2:4])
        assert all(records[rep, m]["endpoint"] == "" for m in METHODS[4:])
        for r in (l, e):
            assert math.isclose(float(r["cert_s"]) + float(r["hc_s"]), float(r["total_s"]))
            assert int(r["links"]) + 1 == int(r["B"])
            assert int(r["C"]) == int(r["C_HC"]) + int(r["D"])
            assert (int(r["witness_bytes"]) > 0) == (rep == 1)
            assert bool(re.fullmatch("[0-9a-f]{64}", r["sha256"])) == (rep == 1)
    path = dict(family=family(tag), system=tag, root=i, shard=shard, cpu=cpu)
    for mode in METHODS:
        a, b = records[1, mode], records[2, mode]
        assert int(a["position"]) + int(b["position"]) == 7
        assert all(a[k] == b[k] for k in (COUNTS if mode in POST else ["B", "T", "bits"]))
        def avg(field):
            return median((float(a[field]), float(b[field])))
        if mode in POST:
            prefix = "" if mode == "lazy" else "eager_"
            for k in COUNTS:
                path[prefix + k] = int(a[k])
            path[mode + "_witness_bytes"] = int(a["witness_bytes"])
            path[mode + "_cert_s"] = avg("cert_s")
            path[mode + "_cert_bytes"] = avg("cert_bytes")
            path[mode + "_total_bytes"] = avg("cert_bytes") + avg("hc_bytes")
            path[mode + "_cert_over_hc"] = avg("cert_s") / avg("hc_s")
            path[mode + "_jit_rows"] = sum(float(r["jit_s"]) > 0 or float(r["hc_jit_s"]) > 0 for r in (a, b))
            if mode == "lazy":
                path["hc_s"], path["hc_bytes"] = avg("hc_s"), avg("hc_bytes")
                path["hc_jit_rows"] = sum(float(r["hc_jit_s"]) > 0 for r in (a, b))
        else:
            path[mode + "_B"] = int(a["B"])
            if mode.startswith("jl"):
                path[mode + "_T"] = int(a["T"])
                path[mode + "_bytes"] = avg("cert_bytes")
                path[mode + "_jit_rows"] = sum(float(r["jit_s"]) > 0 for r in (a, b))
        path[mode + "_s"] = avg("total_s")
    for k in ("N", "B", "T", "D", "W", "depth"):
        assert path[k] == path["eager_" + k]
    n, b, t, c, d, w = (path[k] for k in ("N", "B", "T", "C", "D", "W"))
    m = b - d
    assert 1 <= m <= n and t == b + d + w and w <= 3 * (m - 1)
    assert b + 1 <= c <= min(b + 1 + w, n + 1 + d) and path["eager_C"] == n + 1 + d
    assert t <= 4*b - 2*d - 3 <= 4*b - 3 and c <= 4*b - 3*d - 2 <= 4*b - 2
    path.update(M=m, T_bound=4*b-3, C_bound=4*b-2, T_bound_D=4*b-2*d-3, C_bound_D=4*b-3*d-2,
                C_extra=c-b-1, C_saved=path["eager_C"]-c, W_minus_M=w-m, W_bound=3*(m-1),
                lazy_bytes_per_tube=path["lazy_witness_bytes"]/b,
                eager_bytes_per_tube=path["eager_witness_bytes"]/b)
    for x, y in RATIOS:
        path[x+"_over_"+y] = path[x]/path[y]
    return path


RATIOS = [("B","N"), ("T","N"), ("C","N"), ("T","B"), ("C","B"), ("eager_C","B"),
          ("D","B"), ("W","B"), ("W","M"), ("C_extra","B"), ("T","T_bound"),
          ("C","C_bound"), ("T","T_bound_D"), ("C","C_bound_D"), ("C","eager_C"),
          ("lazy_witness_bytes","eager_witness_bytes"), ("lazy_cert_bytes","eager_cert_bytes"),
          ("lazy_cert_s","eager_cert_s"), ("lazy_s","eager_s")]


def percentile(v, p):
    x = (len(v)-1)*p
    k = int(x)
    return v[k] + (x-k)*(v[min(k+1, len(v)-1)]-v[k])


def distributions(group, rows):
    metrics = [a+"_over_"+b for a, b in RATIOS] + [
        "N","B","T","C","C_HC","D","W","M","C_extra","C_saved","depth","eager_C",
        "hc_s","lazy_cert_s","eager_cert_s","lazy_s","eager_s","lazy_cert_over_hc",
        "eager_cert_over_hc","lazy_witness_bytes","eager_witness_bytes","lazy_bytes_per_tube",
        "eager_bytes_per_tube","hc_bytes","lazy_cert_bytes","eager_cert_bytes",
        "lazy_total_bytes","eager_total_bytes","jl_off_bytes","jl_on_bytes"]
    for k in metrics:
        v = sorted(r[k] for r in rows)
        item = dict(group=group, metric=k, paths=len(v), mean=math.fsum(v)/len(v))
        for label, p in zip(("min","p05","p25","p50","p75","p90","p95","p99","max"),
                            (0,.05,.25,.5,.75,.9,.95,.99,1)):
            item[label] = percentile(v,p)
        top = [r for r in rows if r[k] == v[-1]]
        item.update(max_ties=len(top), example_system=top[0]["system"], example_root=top[0]["root"])
        yield item


def summarize(group, rows):
    result = dict(group=group, paths=len(rows))
    for k, v in rows[0].items():
        if isinstance(v, (int,float)) and k not in ("root","depth","eager_depth","bits","eager_bits") and "_over_" not in k and "_per_" not in k:
            result[k] = sum(r[k] for r in rows)
    for x, y in RATIOS + [("lazy_cert_s","hc_s"),("eager_cert_s","hc_s")]:
        result[x+"_over_"+y] = result[x]/result[y]
    result["max_depth"] = max(r["depth"] for r in rows)
    for name, condition in {
        "B1": lambda r:r["B"]==1,
        "B_lt_N":lambda r:r["B"]<r["N"], "B_eq_N":lambda r:r["B"]==r["N"],
        "T_lt_N":lambda r:r["T"]<r["N"], "T_eq_N":lambda r:r["T"]==r["N"],
        "C_le_N":lambda r:r["C"]<=r["N"], "D_gt_0":lambda r:r["D"]>0,
        "W_gt_0":lambda r:r["W"]>0, "W_le_M":lambda r:r["W"]<=r["M"],
        "T_gt_2B":lambda r:r["T"]>2*r["B"], "T_eq_2B":lambda r:r["T"]==2*r["B"],
        "C_eq_2B":lambda r:r["C"]==2*r["B"], "C_gt_2B":lambda r:r["C"]>2*r["B"],
        "C_gt_B1":lambda r:r["C_extra"]>0, "saved_nodes":lambda r:r["C_saved"]>0,
        "T_tight":lambda r:r["T"]==r["T_bound"], "C_tight":lambda r:r["C"]==r["C_bound"],
        "lazy_faster":lambda r:r["lazy_s"]<r["eager_s"],
        "lazy_smaller":lambda r:r["lazy_witness_bytes"]<r["eager_witness_bytes"],
        "lazy_less_alloc":lambda r:r["lazy_total_bytes"]<r["eager_total_bytes"],
        "B_lt_all_direct":lambda r:r["B"]<min(r[m+"_B"] for m in METHODS[2:]),
        "T_lt_all_accepted":lambda r:r["T"]<min(r[m+"_B"] for m in METHODS[2:]),
        "T_lt_Julia_T":lambda r:r["T"]<min(r[m+"_T"] for m in METHODS[2:4])
    }.items():
        result["paths_"+name] = sum(map(condition, rows))
    return result


def main():
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    records, cpus, shards = read_sources()
    paths = [paired(*k, records[k], cpus[k], shards[k]) for k in sorted(records)]
    OUT.mkdir(exist_ok=True)
    plot_data(paths)
    assert tuple(sum(r[k] for r in paths) for k in ("N", "B", "T", "C")) == (130785,42752,74959,61270)
    assert tuple(len({(r["B"], r[k]) for r in paths}) for k in ("T","C")) == (289,397)
    save("paths.csv", paths)
    save("T_above_2B.csv", (r for r in paths if r["T"]>2*r["B"]))
    groups = {"All":paths,"B>1":[r for r in paths if r["B"]>1],
              "B>=10":[r for r in paths if r["B"]>=10],
              "D=0":[r for r in paths if not r["D"]],"D>0":[r for r in paths if r["D"]],
              "no_HC_or_post_JIT":[r for r in paths if not r["lazy_jit_rows"]+r["eager_jit_rows"]]}
    for column in ("family", "system"):
        by_key = defaultdict(list)
        for r in paths:
            by_key[r[column]].append(r)
        save(column+".csv", [summarize("All", paths)] +
             [summarize(k, v) for k,v in sorted(by_key.items())])
        if column == "family":
            groups.update(by_key)
    save("subsets.csv", (summarize(k,v) for k,v in groups.items()))
    save("distributions.csv", (r for k, v in groups.items() for r in distributions(k, v)))
    print(json.dumps(summarize("All", paths), indent=2))


if __name__ == "__main__":
    main()
