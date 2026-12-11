"""Translate this fixture's actual ordered Rust register program, without simplification."""
import json
import re
import sys
from pathlib import Path

def translate(path):
    lines = Path(path).read_text().splitlines()
    assert json.loads(lines[0][2:]) == ["__parameter__", "x", "y", "z", "l"]
    outs = json.loads(lines[1][2:])
    assert len(outs) == 16
    out = ["function rustjac(x,t,extra...)", "cc=ringof(first(x))", "v0=t",
           "v1,v2,v3,v4=x"]
    constants = []
    for line in lines[2:]:
        if line.startswith("C "):
            _, re_part, im_part = line.split()
            assert re.fullmatch(r"-?[0-9]+", re_part) and im_part == "0"
            constants.append(int(re_part))
            continue
        assert line.startswith("I ")
        if line == "I Nop":
            continue
        m = re.fullmatch(r"I (\w+)\((\d+)(?:, (\d+))?\)", line)
        if not m:
            raise ValueError(line)
        op, dst, arg = m.groups()
        v = "v" + dst
        if op in {"Move","Add","Mul"}:
            rhs = f"registermul({v},v{arg})" if op == "Mul" else {"Move":"","Add":v+"+"}[op]+"v"+arg
        elif op in {"Scalar","AddScalar","MulScalar"}:
            c = f"cc({constants[int(arg)]})"
            rhs = {"Scalar":f"asconstant(first(x),{c})","MulScalar":v+"*"+c,"AddScalar":v+"+"+c}[op]
        elif op in {"Neg","Zero"}:
            rhs = "-"+v if op == "Neg" else "zero(first(x))"
        else:
            raise ValueError(line)
        out.append(v+"="+rhs)
    out.extend(["reshape(["+",".join("v"+str(i) for i in outs)+"],4,4)", "end"])
    return "\n".join(out)+"\n"

if __name__ == "__main__":
    Path(sys.argv[2]).write_text(translate(sys.argv[1]))
