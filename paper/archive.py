"""Fetch and check the paired raw data; never execute anything from an archive."""
import csv
import argparse
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import zipfile

paper = Path(__file__).resolve().parent
sources = json.loads((paper/"raw.json").read_text())
root = paper.parent
# These belong to the original paired run, not the 44-problem main table.
excluded = {"gl16", "gl36", "gl37"}
generation_env = {
    "Project.toml": "c1a4501c34b441aa103c115117219f06b5eda9473073623b02f7d370185f696c",
    "Manifest.toml": "27b6992a6746d5b4c22c8d70c939a8bd553ba2d47b175f4d9d826907f07dfedb",
}


def get(name, offline=False):
    s = sources[name]
    folder = paper/"benchmark"/"raw"
    folder.mkdir(exist_ok=True)
    file = folder/(name+".zip")
    if not file.is_file():
        if offline:
            raise FileNotFoundError(file)
        url = f"https://nightly.link/klee669/CertifiedHomotopyTracking.jl/actions/artifacts/{s['id']}.zip"
        data = subprocess.check_output(["curl","-fsSL","--retry","3","--proto","=https",
          "--proto-redir","=https","--connect-timeout","15","--max-time","100",
          "--max-filesize",str(s["size"]),url])
    else:
        data = file.read_bytes()
    assert len(data)==s["size"] and hashlib.sha256(data).hexdigest()==s["sha256"], name
    if not file.is_file():
        file.write_bytes(data)
    return zipfile.ZipFile(io.BytesIO(data))


def check(name, z, destination):
    assert z.read("revision").decode().strip()==sources[name]["revision"]
    inputs = dict(line.split(None,1)[::-1] for line in z.read("inputs.sha256").decode().splitlines())
    seen = set()
    for t in sorted(a for a in z.namelist() if a.endswith(".paired.tsv")):
        tag = t.removesuffix(".paired.tsv")
        assert re.fullmatch("[A-Za-z0-9-]+",tag)
        for f, digest in generation_env.items():
            assert inputs[f] == digest, f
        for f in [f"paper/inputs/{tag}/roots.txt",f"paper/inputs/{tag}/system.jl"]:
            assert hashlib.sha256((root/f).read_bytes()).hexdigest()==inputs[f],f
        for row in csv.DictReader(io.StringIO(z.read(t).decode()), delimiter="\t"):
            mode = row["method"]
            if row["round"]!="1" or mode not in ("lazy","eager"):
                continue
            i = int(row["root"])
            assert row["system"]==tag and row["status"]=="success" and i>0
            key = f"{tag}-{i}-{mode}.wit"
            assert key not in seen
            seen.add(key)
            b = z.read(key)
            assert int(row["witness_bytes"])==len(b)
            assert hashlib.sha256(b).hexdigest()==row["sha256"]
            header = b.split(b"\n",1)[0].decode().split()
            kind = "boundaries" if mode=="lazy" else "allnodes"
            B = int(row["B"])
            assert header[:3]==["CHT-ROUCHE","2",kind] and int(header[4])==B
            nodes = B+1 if mode=="lazy" else int(row["C"])
            assert b.count(b"\nN ")==nodes and b.count(b"\nT ")==B
            if tag in excluded:
                continue
            folder = destination/"witness"
            folder.mkdir(exist_ok=True)
            (folder/key).write_bytes(b)
            yield (name,tag,i,mode,B,nodes,len(b),len(gzip.compress(b,compresslevel=9,mtime=0)),row["sha256"])
    assert seen and seen == {f for f in z.namelist() if f.endswith(".wit")}


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--output", type=Path, default=root)
    parser.add_argument("batches", nargs="*")
    args = parser.parse_args()
    destination = args.output
    result = destination/"replay"
    result.mkdir(exist_ok=True, parents=True)
    rows = []
    for name in args.batches or sources:
        if name not in sources:
            parser.error(f"Unknown batch {name}")
        path = root/"download"/(name+".zip")
        if path.is_file():
            assert hashlib.sha256(path.read_bytes()).hexdigest()==sources[name]["sha256"]
        with (zipfile.ZipFile(path) if path.is_file() else get(name, args.offline)) as z:
            records = list(check(name,z,destination))
        print(name,len(records),"verified",flush=True)
        rows.extend(records)
    assert len(rows)==len(set(r[1:4] for r in rows))
    with (result/"files.tsv").open("w") as out:
        w = csv.writer(out,delimiter="\t",lineterminator="\n")
        w.writerow("job system root mode B nodes bytes gzip sha256".split())
        w.writerows(sorted(rows))
