# Homotopies and Systems

Use `@variables` to declare the unknowns. Their order fixes the order of
the starting coordinates and the returned solution. Ordinary Julia numbers
are accepted, including complex numbers and rationals. A decimal such as
`0.1` is already rounded; use `1//10` for the exact rational input.

## Evaluation Example

In `straight_line_homotopy(F, G, vars)`, the **second** system `G` supplies
the starting roots. The path runs from `gamma * G` to `F`. The low-level
evaluators below use the field attached to `H`.

```@repl homotopy_evaluation
using CertifiedHomotopyTracking
@variables x y;
F = [x^2 + y - 2, y^2 + x - 2];
G = [x^2 - 1, y^2 - 1];

H = straight_line_homotopy(F, G, [x, y]; precision=128, gamma=1+im);
point = [H.CC(1), H.CC(1)];
t = H.CC(1//4);

evaluate_H(H, point, t)
evaluate_Jac(H, point, t)
evaluate_dt(H, point, t)
```

## Direct Homotopy Example

```@repl direct_homotopy
using CertifiedHomotopyTracking
@variables x y t;
gamma = 1 + im;
compiled = compile_homotopy([(1 - t) * gamma * (x^3 - 1) + t * (x^3 + 2y - 2),
                             (1 - t) * gamma * (y^2 - 1) + t * (y^2 + x - 2)],
                            [x, y], t);
res = track_path(compiled, [1, 1])
success(res)
solution(res)
```

```@setup direct_homotopy
@assert success(res)
```

## Parameter edges

Compile the equations once. Specialize the parameter values on each edge,
in the order given to `compile_edge_homotopy`. Here `a` and `b` move
linearly while their product makes the equation quadratic in time.

```@repl parameter_edge
using CertifiedHomotopyTracking
@variables x a b;
family = compile_edge_homotopy([x - a*b], [x], [a,b]);
edge_system = make_edge_system(family, [1,1], [2,3]; precision=128);
input = CircuitInput(edge_system);
input.degree, input.time_degree
path = certify_posteriori(input, [1])
solution(path)
```

```@setup parameter_edge
@assert input isa PolynomialInput && input.time_degree == 2
@assert success(path) && Nemo.contains(real(only(certified_region(path))), 6)
```

Use a new specialized system for a different edge. For several starting
roots on the same edge, reuse `prepare_tracker(input)` or
`prepare_certifier(input)`. Both start from the affine equations; choose a
chart at tracking or certification time. For denominators, see
[Rational circuits](posteriori/rational.md).

## API

```@docs
straight_line_homotopy
compile_homotopy
compile_system
compile_edge_homotopy
make_edge_system
SpecializedHomotopy
CompiledHomotopy
HomotopySourceData
evaluate_H
evaluate_Jac
evaluate_dt
system_with_precision
```
