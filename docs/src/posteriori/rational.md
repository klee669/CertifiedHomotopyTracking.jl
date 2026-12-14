# Rational Circuits (experimental)

A coefficient such as `1//3` does not select this backend. A variable
denominator or negative power still present after compilation does.
Use `input isa PolynomialInput` to tell the cases apart.

The general circuit backend uses no chart change, denominator clearing
or extra variable. Here the exact branch is known, so we can supply
samples explicitly. The verifier still checks the original rational equation.

```@example rational_path
using CertifiedHomotopyTracking
@variables x t
H = compile_homotopy([1/(2+x) - (2-t)*(1//4)], [x], t)
input = CircuitInput(H; precision=128)
tr = (; success=true, trace=[(; t=s, x=ComplexF64[4/(2-s)-2]) for s in 0:1//8:1])
path = certify_posteriori(input, [0]; trace=tr)
@assert path.success
path.method, path.counts, certified_region(path)
```

Omit `trace` to request a numerical HC trace for expressions supported by
HC. If the numerical tracker stalls with a step too small at an all-zero
start, the circuit backend retries once in translated coordinates and
certifies the original equations. Supplied traces are never retracked.
The domain is the domain of the **compiled expression**: a denominator
removed by prior symbolic cancellation is not visible to the checker.
Use integer powers, addition, subtraction, multiplication and division.
Use exact rational literals such as `1//3`, not an already rounded Float64.

## Bounding a reciprocal

On each candidate the circuit retains the constant and linear transverse
terms as polynomials in `z = 2v-1` through degree 10. With `w_j = r_j u_j`,
the remainder bounds the sum of absolute values of all discarded
coefficients in `(z,u)`. For denominator `b` and proposed inverse `q`,
the test requires a bound `delta >= norm(1-b*q)` strictly below one in
this submultiplicative norm. The missing reciprocal tail is bounded by
`norm(q)*delta/(1-delta)`. This also proves nonvanishing on the tube.
Acceptance requires every component of `w - A*H` to have norm strictly
below its radius, in addition to the usual node inclusion and link tests.
Failed bounds trigger shortening or subdivision, not a claim of a pole.
Circuit results have `method=:rouche_circuit`; they are not polynomial
v1 witnesses and do not support `save_certificate` or projective fallback.

[Return to certification options](certification.md#Options) or [inspect a numerical trace](low-level.md).

```@docs
CircuitInput
```
