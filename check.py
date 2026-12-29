"""Check the submitted ZIP, never a registry copy or a repository checkout."""
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time
import zipfile
from datetime import datetime, timezone
from pathlib import Path

archive = Path("CertifiedHomotopyTracking-a76fad0.zip").resolve()
expected = "52dfda47d3749752dfb78665ba38901c410e464e35ceef1e5b6b4490a22cb72f"
out = Path(sys.argv[1]).resolve()
out.mkdir(parents=True, exist_ok=False)
julia = shutil.which(os.environ.get("JULIA", "julia"))
flags = os.environ.get("JULIA_FLAGS", "--color=no")
env = dict(os.environ, JULIA_NUM_PRECOMPILE_TASKS="2", JULIA_PKG_PRECOMPILE_AUTO="0",
           JULIA_NUM_THREADS="2", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
           JULIA_LOAD_PATH="@:@stdlib")


def utc():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def info(*args):
    return subprocess.check_output(args, text=True, env=env).strip()


def audit(root):
    names = set()
    for entry in (root/"SHA256SUMS").read_text().splitlines():
        expected_file, rel = entry.split("  ", 1)
        if rel in names or sha(root/rel) != expected_file:
            raise ValueError(f"file mismatch: {rel}")
        names.add(rel)
    if len(names) != 705:
        raise ValueError("unexpected manifest size")
    return len(names)


def execute(root, target, attempt=1):
    cmd = ["make", target, "JULIA="+julia, "THREADS=2", "JULIA_FLAGS="+flags]
    label = target if attempt == 1 else f"{target}-{attempt}"
    print(utc(), label, flush=True)
    start = time.monotonic()
    log = out/(label+".log")
    with log.open("wb") as stream:
        code = subprocess.run(cmd, cwd=root, env=env, stdout=stream, stderr=subprocess.STDOUT).returncode
    note = {"exit":code, "elapsed_s":round(time.monotonic()-start, 2)}
    result["steps"][label] = note
    print(label, note, flush=True)
    if code:
        print(log.read_text(errors="replace")[-3000:], flush=True)
    return code


def expected_tests(root):
    # Match only top-level test sets from the files included by this ZIP.
    folder = root/"test"
    main = (folder/"runtests.jl").read_text()
    scripts = re.findall(r'^include\("([^"]+)"\)', main, re.M)
    names = []
    for code in [*((folder/name).read_text() for name in scripts), main]:
        names.extend(re.findall(r'^@testset "([^"]+)" begin', code, re.M))
    if not names or len(names) != len(set(names)):
        raise ValueError("could not enumerate unique test sets")
    return names


def prepare_crisp(root):
    # GAP's "latest" URL can refer to a newer release. Do not change its pin.
    script = """
        import Pkg
        tree = Base.SHA1("85ac41f54aedd09fb370d977dd6ee3309684056d")
        if !Pkg.Artifacts.artifact_exists(tree)
            url = "https://github.com/bh11/crisp/releases/download/CrISP-1.4.8/crisp-1.4.8.tar.bz2"
            sha = "3360e17c1611a2ab1654d982aade5566a1c048c795675e321cbf15d06248d569"
            println(url, " SHA256 ", sha)
            ok = Pkg.Artifacts.download_artifact(tree, url, sha)
            ok === true || error(string(ok))
        end
        Pkg.Artifacts.verify_artifact(tree) || error("CrISP tree mismatch")
        println("Verified GAP_pkg_crisp ", tree)
    """
    with (out/"crisp.log").open("wb") as stream:
        subprocess.run([julia, "--startup-file=no", "--project=.", "-e", script],
                       cwd=root, env=env, stdout=stream, stderr=subprocess.STDOUT, check=True)
    print((out/"crisp.log").read_text(), flush=True)
    result["crisp_verified"] = True


def run(root):
    if result["sha256"] != expected:
        raise ValueError("ZIP digest mismatch")
    with zipfile.ZipFile(archive) as z:
        z.extractall(root.parent)
    result["files_before"] = audit(root)
    result["project_sha256"] = sha(root/"Project.toml")
    result["manifest_sha256"] = sha(root/"Manifest.toml")
    result["julia"] = info(julia, "--startup-file=no", "--version")
    if result["julia"] != "julia version 1.12.6":
        raise ValueError(result["julia"])
    result["make"] = info("make", "--version").splitlines()[0]
    result["host"] = (info("sw_vers") if sys.platform == "darwin" else
                      Path("/etc/os-release").read_text().splitlines()[0])
    result["cpu"] = (info("sysctl", "-n", "machdep.cpu.brand_string") if sys.platform == "darwin"
                     else next((s.split(":",1)[1].strip() for s in info("lscpu").splitlines()
                                if s.startswith("Model name:")), platform.machine()))
    print(result["host"], result["cpu"], result["julia"], flush=True)
    prepare_crisp(root)
    for attempt in (1,2,3):
        if not execute(root, "install", attempt):
            break
        if attempt == 3:
            raise RuntimeError("make install failed")
        time.sleep(8)
    if execute(root, "example"):
        raise RuntimeError("make example failed")
    shutil.copyfile(root/"build/example.txt", out/"example.txt")
    if (out/"example.txt").read_bytes() != (root/"driver/expected_output.txt").read_bytes():
        raise ValueError("example report differs")
    result["example_matches"] = True
    if execute(root, "test"):
        raise RuntimeError("make test failed")
    result["files_after"] = audit(root)
    summary = []
    lines = (out/"test.log").read_text(errors="replace").splitlines()
    for i, line in enumerate(lines):
        if "Test Summary:" not in line:
            continue
        title, counts = lines[i+1].rsplit("|", 1)
        numbers = counts.split()
        if not re.search(r"Pass\s+Total\s+Time", line) or numbers[0] != numbers[1]:
            raise ValueError((line,lines[i+1]))
        summary.append([title.strip(),int(numbers[0])])
    result["testsets"] = summary
    result["passed"] = sum(n for _,n in summary)
    if [name for name,_ in summary] != expected_tests(root):
        raise ValueError(f"test names do not match the archive: {summary}")
    result["status"] = "passed"
    print("Passed",result["passed"],"assertions in",len(summary),"test sets",flush=True)


result = dict(start=utc(), sha256=sha(archive), status="failed", system=platform.system(),
              arch=platform.machine(), kernel=platform.release(), threads=2, blas_threads=1,
              julia_flags=flags, runner=os.environ.get("ImageVersion"), steps={})
try:
    with tempfile.TemporaryDirectory(prefix="CHT portability ") as tmp:
        run(Path(tmp)/"CertifiedHomotopyTracking")
finally:
    result["end"] = utc()
    (out/"result.json").write_text(json.dumps(result, indent=2,ensure_ascii=False)+"\n")
