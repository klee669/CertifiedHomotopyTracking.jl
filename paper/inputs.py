"""Validate stage-8 start indices over Q[i]; no floating-point comparisons."""
import ast
from fractions import Fraction as Q
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent


def parse(text):
    text = re.sub(r'big"(\d+)"', r'\1', text).replace("//", "/").strip()

    def read(node):
        if isinstance(node, ast.List):
            return [read(x) for x in node.elts]
        if isinstance(node, ast.Constant):
            return Q(ast.get_source_segment(text, node)), Q(0)
        if isinstance(node, ast.Name) and node.id == 'I':
            return Q(0), Q(1)
        if isinstance(node, ast.Call) and node.func.id == 'C':
            args = [read(x) for x in node.args]
            if len(args) == 1:
                return args[0]
            assert len(args) == 2 and all(v == 0 for _, v in args)
            return args[0][0], args[1][0]
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
            a, b = read(node.operand)
            return -a, -b
        if isinstance(node, ast.BinOp):
            a, b = read(node.left)
            c, d = read(node.right)
            if isinstance(node.op, ast.Add):
                return a+c, b+d
            if isinstance(node.op, ast.Sub):
                return a-c, b-d
            if isinstance(node.op, ast.Mult):
                return a*c-b*d, a*d+b*c
            if isinstance(node.op, ast.Div) and d == 0:
                return a/c, b/c
        raise ValueError(text)
    return read(ast.parse(text, mode='eval').body)


def load(tag):
    path = HERE/'inputs'/tag
    data = json.loads((path/'full.json').read_bytes())
    lines = (path/'roots.txt').read_text().splitlines()
    assert len(lines) == len(data['fiber']) and len(data['path']) == 2
    for i, (line, x) in enumerate(zip(lines, data['fiber']), 1):
        assert len(x) == len(data['variables'])
        assert parse(line) == [parse(z) for z in x], (tag, i)
    return data


if __name__ == '__main__':
    sizes = {p.name: len(load(p.name)['fiber']) for p in sorted((HERE/'inputs').iterdir())}
    print("Source pool:", len(sizes), 'systems;', sum(sizes.values()), 'starts')
    assert len(sizes) == 48 and sum(sizes.values()) == 3498
    cohort = json.loads((HERE/"benchmark/starts.json").read_text())
    assert {k:v for k,v in sizes.items() if k not in cohort} == {
        'gl16':64, 'gl26':100, 'gl36':1, 'gl37':1}
    assert all(sizes[k]==n for k,n in cohort.items())
    print("Paper cohort:",len(cohort),"problems;",sum(cohort.values()),"starts")
