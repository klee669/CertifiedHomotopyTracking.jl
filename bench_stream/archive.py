"""Use only the four published Dense (5,4) archives. No path generation."""
from pathlib import Path
import hashlib, os, subprocess, zipfile, csv, io

archives = {
    17768345271: "4a6d38cc0d1df6a863431234c2a6fb890fc74a505092c3af80d783511fb66a91",
    17778793777: "8537850a12a3a7b7beae7af7ef2eed9e48192a7ec06ba676631d8186bc32953b",
    17788697292: "a48ee8b20aedd8dab1e4815176b3a314a400aba4a240d22fbb848dd5ab2053bc",
    17792854205: "eaea058f338a8d22e11e71f19382683956bf7fc6ca391b9b84d5af05936dbccc",
}

path = Path("witness")
path.mkdir(exist_ok=True)
rows = {}
for artifact, digest in archives.items():
    file = Path(f"{artifact}.zip")
    if not file.exists():
        subprocess.run(["curl", "-fsSL", "--retry", "3", "--proto", "=https", "--proto-redir", "=https",
                        "-H", "Authorization: Bearer " + os.environ["GH_TOKEN"],
                        "https://api.github.com/repos/klee669/CertifiedHomotopyTracking.jl/actions/artifacts/"
                        + str(artifact) + "/zip", "-o", str(file)], check=True)
    assert hashlib.sha256(file.read_bytes()).hexdigest() == digest
    with zipfile.ZipFile(file) as z:
        inputs = dict(line.split(None,1)[::-1] for line in z.read("inputs.sha256").decode().splitlines())
        for name in ("system.jl", "roots.txt", "Project.toml", "Manifest.toml"):
            src = name if name.endswith(".toml") else "paper/inputs/dense5d4/" + name
            local = name if name.endswith(".toml") else "bench_stream/" + name
            assert hashlib.sha256(Path(local).read_bytes()).hexdigest() == inputs[src]
        for row in csv.DictReader(io.StringIO(z.read("dense5d4.paired.tsv").decode()),delimiter="\t"):
            if row["round"] != "1" or row["method"] != "lazy":
                continue
            i, n = int(row["root"]), int(row["B"])
            assert 1 <= i <= 1024 and i not in rows and row["status"] == "success"
            data = z.read(f"dense5d4-{i}-lazy.wit")
            assert hashlib.sha256(data).hexdigest() == row["sha256"]
            assert data.startswith(f"CHT-ROUCHE 2 boundaries 5 {n}\n".encode())
            rows[i] = (n, row["sha256"])
            (path / f"{i}.wit").write_bytes(data)
assert len(rows) == 1024 and sum(n for n,_ in rows.values()) == 13977
with open("out/files.tsv","w") as out:
    for i, (n,h) in sorted(rows.items()):
        print(i, n, h, sep="\t", file=out)
