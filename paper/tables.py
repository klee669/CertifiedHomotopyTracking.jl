"""Format the manuscript tables from the audited, per-path measurements."""
import csv
import json
from collections import Counter
from math import fsum
from pathlib import Path

base = Path(__file__).resolve().parent
out = base / "tables"


def read(filename):
    with (base / filename).open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t" if filename.endswith(".tsv") else ","))


def save(filename, header, rows):
    with (out / filename).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def total(rows, key, places=2):
    return f"{fsum(float(r[key]) for r in rows):.{places}f}"


def count(rows, key):
    return sum(int(r[key]) for r in rows)


def time_seconds(rows):
    return fsum(float(r["ms"]) for r in rows) / 1000


out.mkdir(exist_ok=True)
for campaign in ("arxiv","v2.1.0"):
    if not (base / "verification" / campaign / "per_file.csv").is_file():
        raise SystemExit(f"Missing complete {campaign} verification data; run sh paper/check.sh")
paths = read("benchmark/results/paths.csv")
starts = json.loads((base / "benchmark/starts.json").read_text())
assert Counter(p["system"] for p in paths) == starts
assert len(starts) == 44 and len(paths) == 3332

# Identifiers refer to the archived input, not just the target equations.
families = {
    "Univariate": [f"gl{i}" for i in range(1, 7)] + [f"wilk{i}" for i in range(20, 31)],
    "Dense multivariate": ["gl9", "gl10", "gl11", "dense4d3", "dense4d4", "dense5d3",
                           "dense5d4", "gl24", "gl25"],
    "Katsura": ["gl15", "kat6", "kat7", "gl17"],
    "ED": [s for s in starts if s.startswith("seed")],
    "Cubic surfaces": ["lines27-green-1", "lines27-green-2"],
}
assert Counter(tag for tags in families.values() for tag in tags) == Counter(starts.keys())
costs = []
for family, tags in [*families.items(), ("Total", list(starts))]:
    group = [p for p in paths if p["system"] in tags]
    costs.append([family, len(group), *(count(group, k) for k in ("N", "B", "T")),
                  *(total(group, k) for k in ("hc_s", "lazy_cert_s", "lazy_s"))])
save("5.2-cost.csv", "family paths N B T HC_s certification_s total_s", costs)

coarse = {(r["case"], r["mode"]): r for r in read("coarsening/summary.csv")}
cases = ["wilk20-12", "gl2-1", "gl9-1", "dense4d3-1", "dense5d3-1", "gl36-1",
         "gl37-1", "kat6-1", "kat7-1", "lines27-green-1-1", "seed4-m5-1", "seed4-m7-1"]
save("5.2-examples.csv", "case N B T",
     [[case, *(coarse[case, "adaptive"][k] for k in ("N", "B", "T"))]
      for case in ("gl36-1", "kat6-1", "seed4-m7-1")])
selection = []
for case in cases:
    row = [case, coarse[case, "adaptive"]["N"]]
    for mode in ("consecutive", "whole", "adaptive"):
        r = coarse[case, mode]
        row.extend([r["B"], r["T"], f"{float(r['ms']):.1f}"])
    selection.append(row)
save("5.3-coarsening.csv", "case N consecutive_B T1 ms1 whole_B T2 ms2 adaptive_B T3 ms3", selection)

density = read("density/four_paths.tsv")
save("5.4-density.csv", "system cap N B T C ms",
     [[r["system"], "default" if r["denom"] == "0" else "1/"+r["denom"],
       *(r[k] for k in ("N", "lazy_B", "lazy_T", "lazy_C")), f"{float(r['lazy_ms']):.2f}"]
      for r in density if r["system"] in ("dense5d4", "seed4-m5") and r["denom"] in ("0", "128", "512")])

moving = read("preconditioning/results.csv")
strategies = []
for policy in ("fixed", "linear", "quadratic", "adaptive"):
    runs = [r for r in moving if r["policy"] == policy]
    full = {r["case"]: r for r in runs if r["mode"] == "path" and r["complete"] == "1"}
    common = [full[c] for c in cases if not c.startswith("seed")]
    frozen = [r for r in runs if r["mode"] == "frozen"]
    assert count(frozen, "T") == 424
    row = [policy, count(common, "B"), f"{time_seconds(common):.3f}"]
    row.extend(full[c]["B"] if c in full else "" for c in cases[-2:])
    row.extend([count(full.values(), "B"), f"{time_seconds(full.values()):.2f}"] if len(full) == 12 else ["", ""])
    strategies.append([*row, count(frozen, "B")])
save("5.5-preconditioning.csv", "policy non_ED_B non_ED_s ED5_B ED7_B all_B all_s frozen_accepted", strategies)

selected = [f"wilk{i}" for i in range(20, 31)] + families["Univariate"][:6]
selected += families["Dense multivariate"] + families["Katsura"]
groups = {tag: [tag] for tag in selected}
for m in (3, 5, 7):
    groups[f"ED-m{m}"] = [tag for tag in families["ED"] if tag.endswith(f"-m{m}")]
groups["Cubic surfaces"] = families["Cubic surfaces"]
assert len(groups) == 34 and Counter(tag for tags in groups.values() for tag in tags) == Counter(starts.keys())
comparison = []
for label, tags in groups.items():
    rows = [r for r in paths if r["system"] in tags]
    row = [label, len(rows), count(rows, "B"), total(rows, "lazy_s")]
    for method in ("jl_off", "jl_on", "arb_off", "arb_on"):
        row.extend([count(rows, method+"_B"), total(rows, method+"_s")])
    comparison.append(row)
save("5.6-trackers.csv", "input paths B post_s affine_steps affine_s homog_steps homog_s "
     "arb_affine_steps arb_affine_s arb_homog_steps arb_homog_s", comparison)
print("Comparison: rows, paths, faster than both Julia direct runs:", len(comparison),
      sum(r[1] for r in comparison), sum(float(r[3]) < min(float(r[5]), float(r[7])) for r in comparison))

hardware = [("generation", paths)]
for version, suffix in (("arxiv", "-arxiv"), ("v2.1.0", "")):
    replay = read(f"verification/{version}/per_file.csv")
    assert len(replay) == 2*len(paths)
    assert {(r['system'],r['root'],r['mode']) for r in replay} == {
        (r['system'],r['root'],mode) for r in paths for mode in ('lazy','eager')}
    hardware.append((f"verification-{version}", replay))
    certificates = []
    for mode, key in (("lazy", "C"), ("eager", "eager_C")):
        rows = [r for r in replay if r["mode"] == mode]
        assert len(rows) == len(paths) and all(r["success"] == "True" and r["endpoint"] == "equal" for r in rows)
        certificates.append([mode, count(paths, key), count(rows, "nodes"), f"{count(rows, 'bytes') / 2**20:.2f}",
                             *(total(rows, k) for k in ("gen", "load", "seconds"))])
    save(f"5.7-verification{suffix}.csv", "mode certified stored MiB generation_s load_s verification_s", certificates)
save("5.1-hardware.csv", "study cpu records",
     [[study, cpu, n] for study, rows in hardware
      for cpu, n in sorted(Counter(row["cpu"] for row in rows).items())])
