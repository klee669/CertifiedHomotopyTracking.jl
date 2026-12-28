"""Summarize a separate complete replay without writing to published results."""
from collections import defaultdict
import csv
from math import fsum
from pathlib import Path
from statistics import median
import sys


def key(row):
    return row["system"], row["root"], row["mode"]


def summarize(folder):
    base = Path(__file__).resolve().parent
    with (base/"arxiv/per_file.csv").open() as stream:
        reference = {key(row):row for row in csv.DictReader(stream)}
    assert len(reference)==6664
    rounds = defaultdict(dict)
    manifest = {}
    for file in sorted(folder.glob("*/replay/files.tsv")):
        batch = file.parents[1].name
        with file.open() as stream:
            for row in csv.DictReader(stream,delimiter="\t"):
                k = key(row)
                assert k not in manifest and batch==reference[k]["job"]==row["job"]
                assert all(row[f]==reference[k][f] for f in ("sha256","B","nodes","bytes"))
                manifest[k] = row
        for output in sorted(file.parent.glob("*.tsv")):
            if output==file:
                continue
            with output.open() as stream:
                for row in csv.DictReader(stream,delimiter="\t"):
                    k, n = key(row), int(row["round"])
                    if n==0:
                        continue
                    assert n in (1,2) and n not in rounds[k] and manifest[k]["job"]==batch
                    assert row["status"]=="success" and row["endpoint"]=="equal" and float(row["q"])<1
                    assert row["B"]==manifest[k]["B"] and row["nodes"]==manifest[k]["nodes"]
                    assert int(row["links"])==int(row["B"])-1
                    rounds[k][n]=row
    assert rounds.keys()==manifest.keys()==reference.keys(), "Need all 23 replay batches"
    for (tag,i,mode), pair in rounds.items():
        assert {pair[j]["pos"] for j in (1,2)}=={"1","2"}
        if mode=="lazy":
            assert pair[1]["pos"]!=rounds[tag,i,"eager"][1]["pos"]
    out=csv.writer(sys.stdout,lineterminator="\n")
    out.writerow(["mode","files","tubes","links","stored","MiB","load_s","verification_s","allocated_GiB"])
    for mode in ("lazy","eager"):
        keys=[k for k in rounds if k[-1]==mode]
        def timed(field):
            return fsum(median(float(rounds[k][j][field]) for j in (1,2)) for k in keys)
        def count(field):
            return sum(int(manifest[k][field]) for k in keys)
        out.writerow([mode,len(keys),count("B"),count("B")-len(keys),count("nodes"),
                      f"{count('bytes')/2**20:.2f}",f"{timed('load'):.2f}",
                      f"{timed('seconds'):.2f}",f"{timed('alloc')/2**30:.2f}"])


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=2:
        raise SystemExit("Usage: python3 -IB paper/verification/summarize.py runs/replay")
    summarize(Path(sys.argv[1]))
