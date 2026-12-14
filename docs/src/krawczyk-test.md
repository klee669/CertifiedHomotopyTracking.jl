# Krawczyk Test

These lower-level helpers expose the interval Krawczyk tests used by the path
tracker, Moore-box refinement, and variety certification routines. The core
test goes back to Krawczyk's interval Newton method [krawczyk1969newton](@cite).

For [a posteriori paths](posteriori/certification.md), these tests isolate
roots at fixed times. The Rouché test covers the tube between such
roots. The following low-level routines take explicit ACB values even
though high-level tracking accepts ordinary Julia numbers.

## `krawczyk_test`

The radius must be positive and finite. The threshold must satisfy
`0 < rho <= 1`. Even with `rho=1`, the norm must be **strictly** less
than one. Invalid options raise `ArgumentError`; a valid but inconclusive
test returns `false` as the first element of the result.

```@docs
krawczyk_test
```

```@repl krawczyk_test_example
using CertifiedHomotopyTracking
@variables x y;
CC = AcbField(128);
compiled = compile_system([x^2 + y^2 - 2, x^3 - y], [x, y]);
sys = SpecializedHomotopy(compiled, CC);

x0 = [CC(1.001), CC(0.999)];
t = CC(0);
A = compute_preconditioner(sys, x0, t);

krawczyk_test(sys, x0, t, 1e-2, A)
krawczyk_test(sys, x0, t, 1e-3, A)
```

## `compute_preconditioner`

```@docs
compute_preconditioner
```

## `refine_moore_box`

For a homotopy, use a positive finite initial radius and `max_radius`,
and choose `0 < tau <= 1`. These parameters control the fixed-time
refinement, not the radius search for a moving tube.

```@docs
refine_moore_box
```

```@repl krawczyk_test_example
refined, radius, A_refined, ok = refine_moore_box(sys, x0, t, 1e-4, A);
ok
refined
radius
krawczyk_test(sys, refined, t, radius, A_refined)
```

```@setup krawczyk_test_example
@assert ok && first(krawczyk_test(sys, refined, t, radius, A_refined))
```

## `krawczyk_operator`

```@docs
krawczyk_operator
```

## References

```@bibliography
Pages = [@__FILE__]
```
