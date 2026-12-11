"""Translate this fixture's actual ordered Rust register program, without simplification."""
import json
import re
from fractions import Fraction
import sys
from pathlib import Path

def translate(path, variables=None, name="rustjac", vector=False):
    lines = Path(path).read_text().splitlines()
    variables = ["x","y","z","l"] if variables is None else variables
    assert json.loads(lines[0][2:]) in (["__parameter__"] + variables, ["t"] + variables)
    outs = json.loads(lines[1][2:])
    n=len(variables)
    assert len(outs) == (n if vector else n*n) and re.fullmatch(r"[a-zA-Z_0-9]+",name)
    out = [f"function {name}(x,t,extra...)", "cc=ringof(first(x))", "v0=t"]
    out.extend(f"v{i}=x[{i}]" for i in range(1,n+1))
    constants = []
    for line in lines[2:]:
        if line.startswith("C "):
            _, re_part, im_part = line.split()
            def fmt(s):
                q=Fraction(s)
                if q.denominator==1:
                    return str(q.numerator) if abs(q.numerator)<2**62 else f'big"{q.numerator}"'
                return f'(big"{q.numerator}"//big"{q.denominator}")'
            constants.append(f"cc({fmt(re_part)})" if Fraction(im_part)==0 else f"cc({fmt(re_part)},{fmt(im_part)})")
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
            c = constants[int(arg)]
            rhs = {"Scalar":f"asconstant(first(x),{c})","MulScalar":v+"*"+c,"AddScalar":v+"+"+c}[op]
        elif op in {"Neg","Zero"}:
            rhs = "-"+v if op == "Neg" else "zero(first(x))"
        else:
            raise ValueError(line)
        out.append(v+"="+rhs)
    vals="["+",".join("v"+str(i) for i in outs)+"]"
    out.extend([vals if vector else f"reshape({vals},{n},{n})", "end"])
    return "\n".join(out)+"\n"

if __name__ == "__main__":
    Path(sys.argv[2]).write_text(translate(sys.argv[1]))
