"""Convert archived dyadic Gaussian rationals, without evaluating input code."""
import ast,json,sys
from fractions import Fraction as Q
def pair(n):
    if isinstance(n,ast.Constant) and type(n.value)==int: return Q(n.value),Q(0)
    if isinstance(n,ast.Name) and n.id=="I":return Q(0),Q(1)
    if isinstance(n,ast.UnaryOp) and isinstance(n.op,ast.USub):
        a,b=pair(n.operand);return -a,-b
    a,b=pair(n.left); c,d=pair(n.right)
    if isinstance(n.op,ast.Add):return a+c,b+d
    if isinstance(n.op,ast.Sub):return a-c,b-d
    if isinstance(n.op,ast.Mult):return a*c-b*d,a*d+b*c
    if isinstance(n.op,ast.Div) and not d:return a/c,b/c
    raise ValueError(n)
with open(sys.argv[1]) as f:data=json.load(f)
for row in [*data["path"],data["fiber"][0]]:
    print(" ".join(str(q.numerator)+"//"+str(q.denominator) for s in row for q in pair(ast.parse(s.strip(),mode="eval").body)))
