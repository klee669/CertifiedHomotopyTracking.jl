"""Fetch public replay artifacts by ID. No code from a ZIP is executed."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import subprocess
from zipfile import ZipFile

RUN = 52348822072
HEAD = "11d8e535aa6f1ca4dbdef5496ea9ceda78f598ca"
REPO = "klee669/CertifiedHomotopyTracking.jl"
base = Path(__file__).resolve().parent
dest = base / "v2.1.0"
jobs = set(json.loads((base.parent/"raw.json").read_text())) - {"gl36"}

def fetch(url, limit):
    return subprocess.check_output(["curl", "-fsSL", "--proto", "=https",
        "--proto-redir", "=https", "--max-filesize", str(limit), "--max-time", "90",
        "--retry", "2", url])

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--artifact", nargs=3, metavar=("NAME","ID","SHA256"),
        help="one artifact and its SHA-256 as displayed on the public run page")
    args = parser.parse_args()
    dest.mkdir(exist_ok=True)
    if args.artifact:
        name, artifact, digest = args.artifact
        items = [dict(name=name,id=int(artifact),digest=digest,size_in_bytes=10000000)]
    else:
        listing = json.loads(fetch(f"https://api.github.com/repos/{REPO}/actions/runs/{RUN}/artifacts?per_page=100", 1000000))
        items = listing["artifacts"]
        assert len(items) == listing["total_count"]
        assert all(item["workflow_run"]["head_sha"]==HEAD for item in items)
    for item in items:
        name = item["name"]
        assert name.startswith("replay-") and name[7:] in jobs
        path = dest/(name+".zip")
        digest = item["digest"].removeprefix("sha256:")
        artifact = int(item["id"])
        if path.is_file():
            assert hashlib.sha256(path.read_bytes()).hexdigest() == digest
            continue
        buf = fetch(f"https://nightly.link/{REPO}/actions/artifacts/{artifact}.zip", item["size_in_bytes"])
        assert hashlib.sha256(buf).hexdigest() == digest
        with ZipFile(io.BytesIO(buf)) as z:
            assert z.read("revision").decode().strip()==HEAD
            if "verify.log" not in z.namelist() or b"ERROR:" in z.read("verify.log"):
                print(name, "incomplete")
                for log in ["setup.log","verify.log"]:
                    if log in z.namelist():
                        print(z.read(log).decode()[-1200:])
                continue
            print(name, len(z.read("files.tsv").splitlines())-1, flush=True)
        meta = dict(run=RUN,id=artifact,name=name,digest=digest,head=HEAD)
        path.with_suffix(".json").write_text(json.dumps(meta)+"\n")
        path.write_bytes(buf)
    print("Archived",len(list(dest.glob("replay-*.zip"))),"of",len(jobs))

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to keep digest checks enabled")
    main()
