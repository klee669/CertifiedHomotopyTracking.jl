"""Rebuild the Section 5 data tables and plot coordinates, using only Python 3."""
import argparse
import csv
import math
from collections import Counter
from decimal import Decimal, ROUND_DOWN, ROUND_HALF_UP
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MIX = ROOT / "03_two_variable_validation" / "results"
BENCH = ROOT / "01_benchmark_examples" / "results"
ORDERS = ROOT / "02_predictor_order_tradeoff" / "results"
COMPARE = ROOT / "04_computational_efficiency" / "results"
METHODS = ("adaptive", "constant", "hermite", "order3")
SYSTEMS = [(f, n) for f in ("katsura", "random_dense") for n in range(3, 7)]
LOG = ["min_log10_dt", "q1_log10_dt", "median_log10_dt", "q3_log10_dt", "max_log10_dt"]


def read(path):
    with path.open(newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows or any(None in row or None in row.values() for row in rows):
        raise ValueError(f"Empty or malformed CSV: {path}")
    return rows


def emit(path, rows, check):
    rows = [{k: str(v) for k, v in row.items()} for row in rows]
    if check:
        expected = read(path)
        if rows != expected:
            raise ValueError(f"Recomputed values differ from {path}")
        return
    dest = path.parent / "generated" / path.name.removeprefix("paper_")
    dest.parent.mkdir(exist_ok=True)
    with dest.open("w", newline="") as f:
        w = csv.DictWriter(f, rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(dest.relative_to(ROOT))


def projective_length(m):
    # Simpson quadrature in log(x), split at the switch of the singular values.
    def density(t):
        x = math.exp(t)
        mu = math.sqrt(x**4 + 2.5) / min(x, math.sqrt(2))
        return x * mu * math.hypot(2*x*math.sqrt(2.5)/(x**4+2.5), math.sqrt(2)/(1+2*x*x))

    def integrate(a, b, n):
        h = (b - a) / n
        return h / 3 * (density(a) + density(b) + math.fsum(
            (4 if i % 2 else 2) * density(a + i*h) for i in range(1, n)))

    mid = math.log(2) / 2
    return integrate(0, mid, 2048) + integrate(mid, math.log(m)/2, 32768)


def diagonal(path):
    rows = read(path)
    if [int(r["m"]) for r in rows] != [10**i for i in range(1, 9)]:
        raise ValueError("Expected one row per m in Table 1")
    for r in rows:
        m = int(r["m"])
        length, proj = math.log(m)/2, projective_length(m)
        yield dict(m=m, **{k: int(r[k]) for k in ("P0", "P3", "HL", "DMS")},
                   L=f"{length:.10f}", LHL=f"{length/2:.10f}",
                   P0_L=f"{int(r['P0'])/length:.4f}", P3_L=f"{int(r['P3'])/length:.4f}",
                   HL_LHL=f"{2*int(r['HL'])/length:.4f}", LDMS=f"{proj:.10f}",
                   DMS_LDMS=f"{int(r['DMS'])/proj:.4f}")


def tradeoff(path):
    data = {}
    for r in read(path):
        n, q = int(r["n"]), int(r["q"])
        if (n, q) in data or int(r["degree"]) != 3**n or int(r["seed"]) != 20240626+n:
            raise ValueError(f"Invalid cubic run: {r}")
        validate(r, "max_iterations")
        data[n, q] = r
    if set(data) != {(n, q) for n in range(3, 7) for q in range(7)}:
        raise ValueError("Expected all 28 runs in Figure 3")
    for q in range(7):
        r = data[6, q]
        yield dict(predictor_order=q, status=r["status"], iterations=r["steps"],
                   elapsed_sec=f"{Decimal(r['seconds']):.2f}")


def validate(r, cutoff):
    if int(r["steps"]) <= 0 or not 0 <= float(r["seconds"]) < math.inf:
        raise ValueError(f"Invalid measurement: {r}")
    if r["status"] == "success" and float(r["final_t"]) == 1:
        return
    if (r["status"] == cutoff and int(r["steps"]) == 50000
            and (not r["final_t"] or 0 <= float(r["final_t"]) < 1)):
        return
    raise ValueError(f"Unknown, incomplete or failed record: {r}")


def paths(family, n):
    return 2**(n - (family == "katsura"))


def load_paths(path, methods):
    data = {}
    expected = {(f, n, m, j) for f, n in SYSTEMS for m in methods for j in range(1, paths(f, n)+1)}
    for r in read(path):
        f, n, m, j = r["family"], int(r["n"]), r["method"], int(r["path"])
        key = (f, n, m, j)
        if (key not in expected or key in data
                or int(r["seed"]) != (10000 if f == "katsura" else 20000) + n
                or r["source"] == "rerun_scalar_start" or r["source"] == "rerun_none"):
            raise ValueError(f"Invalid or duplicate path: {key}")
        validate(r, "limit")
        if r["status"] == "success" and m in ("constant", "order3"):
            logs = [float(r[k]) for k in LOG]
            if (not all(math.isfinite(x) for x in logs) or logs != sorted(logs)
                    or not 0 < float(r["min_dt"]) <= float(r["median_dt"]) <= 1
                    or not 0 < float(r["min_radius"]) <= 1):
                raise ValueError(f"Invalid path statistics: {key}")
        data[key] = r
    if expected != set(data):
        raise ValueError(f"{len(expected - set(data))} missing paths. No means computed.")
    print(f"{len(data)} unique records:", dict(Counter(r["status"] for r in data.values())))
    return data


def step_mean(rows):
    censored = any(r["status"] == "limit" for r in rows)
    mean = sum(Decimal(r["steps"]) for r in rows) / len(rows)
    rounded = mean.quantize(Decimal(".01"), rounding=ROUND_DOWN if censored else ROUND_HALF_UP)
    return (">" if censored else "") + str(rounded)


def summarize(data, methods, check):
    # BL is an independently recorded comparison column, never inferred from these paths.
    bl = {r["system"]: r["beltran_leykin"] for r in read(COMPARE / "paper_table.csv")}
    summary, boxes, comparison = [], [], []
    for f, n in SYSTEMS:
        name = f"katsura{n}" if f == "katsura" else f"random(2^{n})"
        total = paths(f, n)
        groups = {m: [data[f, n, m, j] for j in range(1, total+1)] for m in methods}
        for q, m in [(0, "constant"), (3, "order3")]:
            ok = [r for r in groups[m] if r["status"] == "success"]
            if not ok:
                raise ValueError(f"No completed paths for {name}, q={q}")
            means = {"avg_" + k: format(math.fsum(float(r[k]) for r in ok)/len(ok), ".1e")
                     for k in ("min_dt", "median_dt", "min_radius")}
            summary.append(dict(system=name, q=q, paths=total, completed=len(ok),
                                avg_iterations=step_mean(ok), **means))
        if n >= 4:
            first = groups["constant"][0]
            if first["status"] != "success":
                raise ValueError(f"Cannot plot path 1 of {name}")
            boxes.append(dict(system=name, **{k: first[k] for k in [LOG[2], LOG[1], LOG[3], LOG[0], LOG[4]]}))
        if methods == METHODS:
            censored = {m+"_censored": sum(r["status"] == "limit" for r in groups[m]) for m in methods}
            comparison.append(dict(system=name, paths=total, adaptive_constant=step_mean(groups["adaptive"]),
                                   apriori_constant=step_mean(groups["constant"]), hermite=step_mean(groups["hermite"]),
                                   apriori_order3=step_mean(groups["order3"]), beltran_leykin=bl[name], **censored))
    emit(BENCH / "paper_table.csv", summary, check)
    emit(BENCH / "paper_boxplot_statistics.csv", boxes, check)
    if comparison:
        emit(COMPARE / "paper_table.csv", comparison, check)


def pairs(data, left, right, metric="steps"):
    paired = [(r, data[f,n,right,j]) for (f,n,m,j), r in data.items() if m == left
              and r["status"] == data[f,n,right,j]["status"] == "success"]
    wins = sum(float(a[metric]) < float(b[metric]) for a,b in paired)
    print(f"{metric}: {left} < {right} on {wins}/{len(paired)} jointly completed paths")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare with archived tables, without writing")
    parser.add_argument("--rerun", choices=["5.1", "5.2", "5.3", "5.4"],
                        help="use the full generated Julia output for one section")
    args = parser.parse_args()
    if args.check and args.rerun:
        parser.error("Use --check with archived measurements only. Rerun times vary.")
    if args.rerun in (None, "5.1"):
        source = MIX / ("generated/mixed.csv" if args.rerun else "paper_table.csv")
        emit(MIX / "paper_table.csv", diagonal(source), args.check)
    if args.rerun in (None, "5.3"):
        source = ORDERS / ("generated/order_tradeoff.csv" if args.rerun else "paper_paths.csv")
        emit(ORDERS / "paper_table_3_6.csv", tradeoff(source), args.check)
    if args.rerun in (None, "5.2", "5.4"):
        folder = BENCH if args.rerun == "5.2" else COMPARE
        methods = ("constant", "order3") if folder == BENCH else METHODS
        data = load_paths(folder / ("generated/paths.csv" if args.rerun else "paper_paths.csv"), methods)
        summarize(data, methods, args.check)
        pairs(data, "constant", "order3", "median_dt")
        if methods == METHODS:
            pairs(data, "constant", "adaptive")
            pairs(data, "order3", "hermite")
    if args.check:
        print("All archived tables and boxplot statistics agree.")


if __name__ == "__main__":
    main()
