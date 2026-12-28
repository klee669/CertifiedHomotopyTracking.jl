"""Run one paper experiment at a time without modifying published data."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from compare import compare

ROOT = Path(__file__).resolve().parents[2]
PAPER = ROOT / "paper"
JULIA = os.environ.get("JULIA", "julia")
COARSE = [["gl36","gl2","wilk20:12"], ["kat6","kat7","gl9"], ["gl37","dense4d3","dense5d3"],
          ["lines27-green-1","seed4-m5","seed4-m7"]]
MOVING = COARSE[:3] + [["seed4-m5","lines27-green-1"], ["seed4-m7"]]
DENSITY = [["gl36","seed4-m5"],["dense5d4","kat7"]]


def check_source():
    entries = (PAPER/"drivers/release.sha256").read_text().splitlines()
    names = set()
    for line in entries:
        digest, name = line.split(maxsplit=1)
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest, name
        names.add(name)
    assert len(names)==62
    assert {f.relative_to(ROOT).as_posix() for f in (ROOT/"src").rglob("*.jl")} == {
        name for name in names if name.endswith(".jl")}


def batches():
    """Use the exact per-job root ranges, including repeated sampled roots."""
    specs = {}
    starts = json.loads((PAPER/"benchmark/starts.json").read_text())
    seen = set()
    with (PAPER/"benchmark/results/paths.csv").open() as stream:
        for row in csv.DictReader(stream):
            tag, i = row["system"], int(row["root"])
            assert (tag,i) not in seen
            seen.add((tag,i))
            job = row["shard"].removeprefix("table-")
            specs.setdefault(job, {}).setdefault(tag, []).append(i)
    assert seen == {(t,i) for t,n in starts.items() for i in range(1,n+1)}
    assert len(seen)==3332 and len(specs)==23
    # Two original tracker batches used nonlexicographic system order.
    original = {"gl9":["gl9","gl10","gl15"],"ed4":["seed4-m5","seed4-m3","seed4-m7"]}
    result = {}
    for job, tags in specs.items():
        result[job] = []
        order = original.get(job, list(tags))
        assert sorted(order) == sorted(tags)
        for tag in order:
            ids = tags[tag]
            assert ids==list(range(ids[0],ids[-1]+1))
            result[job].append(f"{tag}:{ids[0]}:{ids[-1]}")
    return result


def experiment_plan(study):
    if study in ("main","replay"):
        return batches()
    groups = {"moving":MOVING,"coarsening":COARSE,"density":DENSITY}[study]
    return {str(i):tags for i,tags in enumerate(groups,1)}


def patched_copy(path):
    """Enable the four inverse policies only in the private ablation project."""
    path.mkdir()
    for name in ("Project.toml","Manifest.toml"):
        shutil.copyfile(ROOT/name, path/name)
    shutil.copytree(ROOT/"src", path/"src")
    subprocess.run(["patch","-p1","-i",PAPER/"drivers/preconditioner.patch"],cwd=path,check=True)
    return path


def main():
    if not __debug__:
        raise SystemExit("Use Python without -O to keep checks enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study",choices=["main","coarsening","moving","density","replay"])
    parser.add_argument("--batch",help="one batch ID, default all batches, run serially")
    parser.add_argument("--list",action="store_true",help="show jobs without starting Julia")
    parser.add_argument("--output",type=Path,default=ROOT/"runs")
    args = parser.parse_args()
    check_source()
    study = args.study
    plan = experiment_plan(study)
    if args.batch is not None:
        if args.batch not in plan:
            parser.error(f"unknown batch, choose from {', '.join(plan)}")
        plan = {args.batch:plan[args.batch]}
    if args.list:
        for name,specs in plan.items():
            print(name, *specs)
        return
    env = dict(os.environ, JULIA_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    if study=="main":
        binary = Path(env.get("ALGPATH",ROOT/"dist/algpath")).resolve()
        if not binary.is_file() or not os.access(binary,os.X_OK):
            parser.error("set ALGPATH to an executable file for the six-way comparison")
        env["ALGPATH"] = str(binary)
    target = args.output.resolve()/study
    target.mkdir(parents=True,exist_ok=True)
    for name,specs in plan.items():
        folder = target/name
        folder.mkdir()  # never overwrite timings
        project = patched_copy(folder/"project") if study=="moving" else ROOT
        if study=="replay":
            subprocess.run([sys.executable,"-IB",PAPER/"archive.py","--offline","--output",folder,name],
                           cwd=ROOT,check=True)
        if study=="main":
            cmd = [sys.executable,"-B",PAPER/"batch.py",*specs]
            (folder/"algpath.sha256").write_text(hashlib.sha256(binary.read_bytes()).hexdigest()+"\n")
        else:
            script = ROOT/"bench_density/run.jl" if study=="density" else PAPER/(study+".jl")
            cmd = [JULIA,"--startup-file=no",f"--project={project}","-t1","--heap-size-hint=6G",script]
            if study!="replay":
                cmd.extend(specs)
            if hasattr(os,"sched_getaffinity") and shutil.which("taskset"):
                cmd = ["taskset","-c",str(min(os.sched_getaffinity(0))),*cmd]
        print(study,name,*specs,flush=True)
        subprocess.run(cmd,cwd=folder,env=env,check=True)
        compare(study,name,specs,folder)


if __name__=="__main__":
    main()
