"""Combine the two paired sweeps from their raw records, without running CHT."""
import csv
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

from audit import check_case

base = Path(__file__).resolve().parent
archives = {
    51541997723: ("17751310045", "6eb1fd705324ac089e339bf082dcb8ce8231559c745b2ca9ae9f2db2b8161ed3"),
    51961762750: ("17917852147", "7ca4905d0703c7bb061f2371c6f4555eed45bfdca86c0ee0e55063b5b483a521"),
}
for run, (artifact, digest) in archives.items():
    source = base / f"linux-{artifact}.zip"
    if sha256(source.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Invalid density archive: {source}")
    with ZipFile(source) as z:
        z.extractall(base / f"gha-{run}" / "raw")

cases = {
    "gl36": (51541997723, "Dense Newton (4,3)"),
    "dense5d4": (51961762750, "Dense (5,4)"),
    "kat7": (51961762750, "Katsura-7"),
    "seed4-m5": (51541997723, "ED (seed 4, m=5)"),
}
caps = (0, 32, 64, 128, 256, 512)
refs = {}
rows = []
for tag, (run, title) in cases.items():
    raw = base / f"gha-{run}" / "raw"
    group = []
    for cap in caps:
        stem = f"{tag}-{cap}"
        file = raw / f"{stem}.tsv"
        data = check_case(file, refs)
        assert (data["system"], data["denom"]) == (tag, cap)
        with file.open() as stream:
            reps = list(csv.DictReader(stream, delimiter="\t"))
        assert all(r["paired_endpoint_equal"]=="true" for r in reps)
        assert len({(r["rep"], r["pos"]) for r in reps}) == 8
        assert all(float(r["maxstep"]) <= (1/cap if cap else 1)+1e-12 for r in reps)
        data["run"] = run
        data["problem"] = title
        data["hc_jit_ms"] = float(reps[0]["hc_jit_s"])*1000
        data["trace_sha256"] = reps[0]["trace_hash"]
        for p in ("lazy","eager"):
            data[p+"_witness_bytes"] = (raw/f"{stem}-{p}.wit").stat().st_size
            data[p+"_vs_default"] = round(data[p+"_ms"]/(group[0] if group else data)[p+"_ms"], 5)
            b, t, d, w = (data[p+"_"+col] for col in ("B","T","D","W"))
            assert t == b+d+w and 1 <= b-d <= data["N"]
            assert w <= 3*(b-d-1)
            if p=="lazy":
                assert b+1 <= data["lazy_C"] <= 4*b-3*d-2
            else:
                assert data["eager_C"] == data["N"]+1+d
        group.append(data)
        print(tag,cap,*(data[k] for k in ("N","lazy_B","lazy_T","lazy_C","eager_C","lazy_D",
              "lazy_W","hc_ms","lazy_ms","eager_ms","ratio","lazy_wins","same_mesh","same_endpoints")))
    rows.extend(group)
    print("default to 1/512 ratios:", {k:round(group[-1][k]/group[0][k],3) for k in
          ("N","lazy_B","lazy_T","lazy_C","eager_C","lazy_ms","eager_ms","lazy_total_ms","eager_total_ms")})
    print("lazy wins:", sum(row["lazy_wins"] for row in group), "/ 24")
    print("distinct HC traces:",len({row["trace_sha256"] for row in group}))
    print("ranges:", {col:(min(row[col] for row in group),max(row[col] for row in group))
                      for col in ("lazy_B","lazy_T","lazy_C","lazy_ms","eager_ms")})
    print("max measured JIT (ms):", max(row[k] for row in group for k in
          ("hc_jit_ms","lazy_max_jit_ms","eager_max_jit_ms")))

with (base/"four_paths.tsv").open("w") as f:
    writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
