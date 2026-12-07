"""Generate a Julia expression from whitelisted tokens, preserving decimal rationals."""
import io, json, re, subprocess, tokenize
from fractions import Fraction
from pathlib import Path

def expression(s, names, numerical=False):
    out = []
    for t in tokenize.generate_tokens(io.StringIO(s.strip()).readline):
        v = t.string
        if t.type in (tokenize.ENDMARKER, tokenize.NEWLINE, tokenize.NL):
            continue
        if t.type == tokenize.NUMBER:
            q = Fraction(v)
            def integer(a):
                return str(a) if abs(a) < 2**62 else f'big"{a}"'
            v = integer(q.numerator) if q.denominator == 1 else f'(big"{q.numerator}"//big"{q.denominator}")'
        elif t.type == tokenize.NAME and v == 'I':
            v = 'C(0,1)' if numerical else 'unit_i'
        elif t.type == tokenize.NAME and v in names:
            pass
        elif t.type != tokenize.OP or v not in {'(',')','*','/','+','-','^'}:
            raise ValueError((v, s[:100]))
        out.append(v)
    return ' '.join(out)

def convert(data, directory):
    vs = data['variables']
    assert data['parameters'] == ['t'] and len(data['path']) == 2
    assert all(re.fullmatch('x[0-9]+',x) for x in vs)
    ids = [*vs,'t']
    eqs = ',\n'.join(expression(s,ids) for s in data['system'])
    assert all(len(f)==len(vs) for f in data['fiber'])
    # Runtime start vectors are not Julia source: parse each decimal directly into Acb.
    def nvec(row):
        return '['+','.join('C('+expression(s,[],True)+')' for s in row)+']'
    (directory/'system.jl').write_text('@variables '+' '.join(ids+['unit_i'])+'\nvs=['+','.join(vs)+']\nF=['+eqs+']\nsys=CH.make_edge_system(CH.compile_edge_homotopy(F,vs,[t];const_vars=[unit_i]),'+','.join(nvec(row) for row in data['path'])+',[C(0,1)])\n')
    (directory/'roots.txt').write_text('\n'.join(nvec(row) for row in data['fiber'])+'\n')

def readgit(repo, rev, path):
    return json.loads(subprocess.check_output(['git','-C',repo,'show',rev+':'+path]))
