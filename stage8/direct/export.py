"""Export algpath circuits without invoking its tracker."""
import json, os, subprocess, sys
from pathlib import Path
from translate import translate

here=Path(__file__).resolve().parents[1]
for tag in sys.argv[2:]:
    root=here/'rust-inputs'
    f=root/tag/'full.json' if (root/tag).is_dir() else root/(tag+'.json')
    data=json.loads(f.read_text())
    n=len(data['fiber'])
    assert n==len((here/'snapshot/inputs'/tag/'roots.txt').read_text().splitlines())
    vs=data['variables']
    p=Path("programs")/tag
    p.mkdir(exist_ok=True,parents=True)
    subprocess.run([sys.argv[1],"--arithmetic","arb","--homogenize",str(f)],
                   check=True,env=dict(os.environ,EXPORT_CHARTS=str(p.resolve())))
    parts=[]
    for i in range(len(vs)+1):
        order=vs if not i else ["__homogenization_variable__",*vs[:i-1],*vs[i:]]
        for op in ("j","f","dt"):
            parts.append(translate(p/f"{op}-{i}.slp",order,f"bulk_{op}{i}",vector=op!="j"))
    for op in ("j","f","dt"):
        parts.append("const compiled_"+op+"=Function["+ ",".join(f"bulk_{op}{i}" for i in range(1+len(vs)))+"]\n")
    (p/"charts.jl").write_text("\n".join(parts))
    print(tag,n,len(vs),flush=True)
