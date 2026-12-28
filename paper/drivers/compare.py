"""Compare a fresh batch with the archived discrete outcomes, not its timings."""
import csv
from pathlib import Path
from zipfile import ZipFile

PAPER = Path(__file__).resolve().parents[1]
COARSE = ["simple","katsura","dense","geometry"]
NAMES = {
    "main": "benchmark/tables/table-{}.zip",
    "coarsening": "coarsening/coarsening-{}.zip",
    "density": "density/linux-{}.zip",
    "moving": "preconditioning/moving-{}.zip",
    "replay": "verification/v2.1.0/replay-{}.zip",
}
BATCH = {"coarsening": COARSE, "moving": COARSE[:3]+["ed5","ed7"],
         "density":["17751310045","17917852147"]}
# Match per-start, per-round records. Reject a changed result, missing or
# duplicated row, even if the sum over the whole batch is unchanged.
FIELDS = {
    "main": ("system root round method", "status N B T C C_HC D W depth links bits endpoint"),
    "coarsening": ("mode round","N B T C D W depth links"),
    "moving": ("mode policy round","status N B T R C D depth links cubic kept rescued"),
    "density": ("tag k rep policy","status N B T C D W depth links paired_endpoint_equal"),
    "replay": ("system root round mode","status B nodes links endpoint failed_tube"),
    "dag": ("pairs","passed minimum path"),
    "check": ("policy","status tubes links same_end"),
}


def compare_file(study, name, archived, fresh):
    keys, fields = (s.split() for s in FIELDS[study])
    def index(data):
        result = {}
        for row in csv.DictReader(data.decode().splitlines(),delimiter="\t"):
            key = tuple(row[k] for k in keys)
            assert key not in result, (name, "duplicate", key)
            result[key] = tuple(row[k] for k in fields)
            if study in ("check","replay"):
                assert float(row["max_q" if study=="check" else "q"]) < 1, (name,key)
                assert row["status"]=="success" and (row["endpoint"]=="equal" if study=="replay"
                                                       else row["same_end"]=="true"), (name,key)
        return result
    ref, got = index(archived), index(fresh)
    assert ref.keys()==got.keys(), (name, "coverage", list(ref.keys() ^ got.keys())[:3])
    for key in ref:
        assert ref[key] == got[key], (name,key,dict(zip(fields,ref[key])),dict(zip(fields,got[key])))
    return len(ref)


def compare(study, name, specs, folder):
    data = folder/("replay" if study=="replay" else "out")
    label = BATCH[study][int(name)-1] if study in BATCH else name
    files = {}
    for spec in specs:
        tag, *idx = spec.split(":")
        case = tag + "-" + (idx[0] if idx else "1")
        if study=="main":
            files[tag+".paired.tsv"]=study
        elif study=="replay":
            files[tag+".tsv"]=study
        elif study=="density":
            files.update({f"{tag}-{k}.tsv":study for k in (0,32,64,128,256,512)})
        else:
            files[case+".tsv"]=study
            if study=="moving":
                files[case+".check"]="check"
    with ZipFile(PAPER/NAMES[study].format(label)) as z:
        if study=="coarsening":
            files.update({f:"dag" for f in z.namelist() if f.endswith(".dag.tsv")})
        n=sum(compare_file(kind, f, z.read(f), (data/f).read_bytes()) for f,kind in files.items())
    print(study,name,n,"records match (times not compared)",flush=True)
