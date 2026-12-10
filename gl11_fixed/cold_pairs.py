import csv
import os
from pathlib import Path
import subprocess
import time

core = str(min(os.sched_getaffinity(0)))
out = Path("results")
with (out / "paths.tsv").open("w") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow("input pair mode rep ready_s first_s path_s tubes rejects links end_t".split())
    for pair in range(1, 5):
        for tag, root in (("gl11", "101"), ("seed4-m5", "1")):
            for mode in (("base", "small") if pair % 2 else ("small", "base")):
                env = dict(os.environ, PC_INPUT=tag, PC_ROOT=root,
                           JULIA_DEPOT_PATH=f"/tmp/depot-{mode}:{Path.home()}/.julia:")
                cmd = ["taskset", "-c", core, "julia", "--compiled-modules=existing",
                       "-t1", f"--project=/tmp/pkg-{mode}", "gl11_fixed/live36.jl"]
                stamps = {}
                reps = []
                with (out / f"{tag}-{pair}-{mode}.log").open("w") as log:
                    start = time.monotonic()
                    with subprocess.Popen(cmd, env=env, text=True, stdout=subprocess.PIPE,
                                          stderr=subprocess.STDOUT) as p:
                        for line in p.stdout:
                            elapsed = time.monotonic() - start
                            log.write(line)
                            if line.startswith("STAMP "):
                                stamps[line.split()[1]] = elapsed
                            if line.startswith("PATH "):
                                _, rep, duration, a, r, links, endpoint = line.split()
                                w.writerow([tag,pair,mode,rep,stamps["hc_ready"],stamps["first"],
                                            duration,a,r,links,endpoint])
                                f.flush()
                                reps.append(int(rep))
                        if p.wait() or reps != list(range(5)):
                            raise RuntimeError(f"{tag}-{pair}-{mode}: {reps}")
                print(tag,pair,mode,stamps["first"],flush=True)
