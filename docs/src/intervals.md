# Interval Arithmetic

The high-level path functions accept ordinary Julia numbers. Use explicit
Nemo fields when you want to inspect an enclosure, evaluate a residual on
a box, or work with [Krawczyk tests](krawczyk-test.md) directly.

## Read an enclosure

An ACB value represents a rectangle in the complex plane. Its real and
imaginary parts are Arb intervals. This example encloses a positive
square root, then checks the residual on the **whole** rectangle.

```@repl read_interval
using CertifiedHomotopyTracking
C = AcbField(128);
R = ArbField(128);
z = C(R("1.4142 +/- 0.0001"), R("0 +/- 0.0001"));
real(z), imag(z)
get_mid(z), convert_to_double_int(z)
Nemo.contains(z^2 - 2, 0)
```

```@setup read_interval
@assert Nemo.contains(z^2-2, 0)
@assert Nemo.overlaps(z, get_mid(z))
```

The residual containing zero is a consistency check, not an existence
or uniqueness test. Likewise, overlap of two endpoint enclosures does
not by itself prove that the corresponding paths coincide.

## Keep the uncertainty when it matters

| Expression | Result |
|:---|:---|
| `certified_region(result)` | Endpoint enclosures in affine coordinates, when available. |
| `get_mid(z)`, `get_mid_vec(xs)` | Point centers in the same complex field. The original radii are lost. |
| `convert_to_double_int(z)` | A floating-point approximation, not an interval bound. |
| `mag_complex(z)` | Upward-rounded floating-point bound on the complex modulus. |
| `norm_inf(xs)` | Maximum of the absolute real and imaginary component bounds over the entries, not an induced matrix norm. |
| `Nemo.contains(z, 0)` | Whether the enclosure contains zero. |
| `Nemo.overlaps(z, w)` | Whether the enclosures intersect. |

Use `1//10` for an exact rational input instead of the already rounded
`0.1`. Converting a binary floating-point number to a wider field cannot
recover the intended decimal. For a new precision, rebuild from the
original inputs where possible.

The rectangular node boxes here differ from the circular coordinate
sections of a [Rouché tube](posteriori/visualization.md). A plotted
rectangle enclosing an entire tube is a further outer approximation.
