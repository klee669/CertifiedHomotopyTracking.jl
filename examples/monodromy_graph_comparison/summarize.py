from pathlib import Path
import re
import statistics

root = Path(__file__).resolve().parent
lines = ["# Homotopy graph comparison", "", "Results with 100 completed trials per condition. Root-count recovery uses the first-edge correspondence count, as in the original scripts. Tracking time excludes group computations and explicit between-trial garbage collection; processes ran concurrently, so timings are descriptive.", "", "| Family | Graph | V | E | Rank | Trials | Full group % | Root count % | Width % | Median tracking seconds | Mean tracking seconds | Retried errors |", "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
metrics = {}
total = 0
finished = 0
for family in ("generic_7", "even_8", "squared_8", "palindrome_8"):
    width = 7 if family == "generic_7" else 3
    for graph, rank in [("complete",3),("flower",3),("book",3),("complete",6),("flower",6),("book",6),("complete",10),("flower",10),("book",10),("flower",5),("book",7)]:
        path = root / family / ("results_posteriori" if family in ("palindrome_8","squared_8") else "results") / f"results_{graph}_rank_{rank}.txt"
        if not path.exists():
            continue
        text = path.read_text()
        count = text.count("G#")
        total += count
        if "tracking error count:" not in text:
            continue
        finished += 1
        vertices = ({3:4,6:5,10:6}[rank] if graph == "complete" else 2*rank+1 if graph == "flower" else rank+2)
        edges = vertices*(vertices-1)//2 if graph == "complete" else 3*rank if graph == "flower" else 2*rank+1
        full = text.count("isomorphic?: true")
        incomplete = int(re.search(r"number of incomplete correspondences: (\d+)", text)[1])
        correct_width = full + sum(int(n) for w,n in re.findall(r"gw = (\d+) occurred (\d+) times", text) if int(w) == width)
        times = [float(t) for t in re.findall(r"tracking seconds: ([0-9.e+-]+)",text)]
        errors = int(re.search(r"tracking error count: (\d+)",text)[1])
        metrics[(family, graph, rank)] = (full, count-incomplete, correct_width)
        lines.append(f"| {family} | {graph} | {vertices} | {edges} | {rank} | {count} | {100*full/count:g} | {100*(count-incomplete)/count:g} | {100*correct_width/count:g} | {statistics.median(times):.3f} | {statistics.mean(times):.3f} | {errors} |")
lines.extend(["", f"Completed result files across archived and current experiments: {finished}. Recorded trials: {total}. Current requested scope is in REQUESTED_RESULTS.md.", "", "`complete` = complete graph; `flower` = triangles sharing one vertex; `book` = triangles sharing one edge.", "", "Palindrome/squared rows use `results_posteriori`; generic/even rows use `results`. Interrupted runs and smoke runs are excluded."])
lines.extend(["", "## Completed comparisons", "", "Rates below are full group / root count / width, in percent.", ""])
for family in ("generic_7", "even_8", "squared_8", "palindrome_8"):
    for rank in (3,6,10):
        if all((family,g,rank) in metrics for g in ("complete","flower","book")):
            values = "; ".join(f"{g}: {' / '.join(str(v) for v in metrics[(family,g,rank)])}" for g in ("complete","flower","book"))
            lines.append(f"- {family}, cycle rank {rank}: {values}.")
    budget = [("complete",10),("flower",5),("book",7)]
    if all((family,g,r) in metrics for g,r in budget):
        values = "; ".join(f"{g}: {' / '.join(str(v) for v in metrics[(family,g,r)])}" for g,r in budget)
        lines.append(f"- {family}, 15 edges: {values}.")
(root / "RESULTS.md").write_text("\n".join(lines)+"\n")
print(f"Completed result files, including earlier scope: {finished}")

requested = [(f,g,r) for f in ("palindrome_8","squared_8") for g,r in [("flower",3),("book",3),("flower",6),("book",6)]]
completed_requested = sum(k in metrics for k in requested)
requested_lines = ["# Palindrome and partially squared degree 8", "", "100 trials per graph. Complete graph rows use the existing original result files (without `_new`). New runs use `posteriori=true` and are restricted to flower/book, cycle ranks 3 and 6. Existing complete results were produced separately and are not a controlled tracker comparison.", "", "| Family | Rank | Graph | Source | Full group % | Root count % | Width % |", "|---|---:|---|---|---:|---:|---:|"]
for family, folder in [("palindrome_8","palindrome"),("squared_8","sum_of_even_degrees_partially_squared")]:
    for rank, nodes in [(3,4),(6,5)]:
        p = root.parent / "univariate_examples" / folder / "degree_8" / f"results_degree_8_{nodes}_nodes.txt"
        text = p.read_text()
        full = 100-int(re.search(r"false count: (\d+)",text)[1])
        roots = 100-int(re.search(r"number of incomplete correspondences: (\d+)",text)[1])
        width = full+sum(int(n) for w,n in re.findall(r"gw = (\d+) occurred (\d+) times",text) if int(w)==3)
        requested_lines.append(f"| {family} | {rank} | complete | existing | {full} | {roots} | {width} |")
        for graph in ("flower","book"):
            k = (family,graph,rank)
            if k in metrics:
                full,roots,width = metrics[k]
                requested_lines.append(f"| {family} | {rank} | {graph} | posteriori | {full} | {roots} | {width} |")
requested_lines.extend(["", f"Requested new comparisons completed: {completed_requested}/8."])
(root / "REQUESTED_RESULTS.md").write_text("\n".join(requested_lines)+"\n")
print(f"Requested new comparisons completed: {completed_requested}/8")
