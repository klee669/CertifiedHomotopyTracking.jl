# Algorithms

For `x^2 = 1 + t`, the two endpoints `1` and `-sqrt(2)` both solve their
respective equations. They do **not** lie on the same continuous solution
over `0 ≤ t ≤ 1`. Checking the residual at each endpoint cannot detect
this mistake. Both path methods must connect the root at the left to the
root at the right.

| | [Direct tracking](tracking/path-tracking.md) | [A posteriori certification](posteriori/certification.md) |
|:---|:---|:---|
| Information before a trial | Current root and accepted history | Numerical samples on both sides |
| Center | Tangent, then Hermite extrapolation | Hermite interpolation |
| Test on the interval | Taylor enclosure of a Krawczyk test | Rouché bound on a moving polydisk |
| Failed trial | Try a shorter step | Shorten on the mesh, then bisect if necessary |
| Unit counted on success | One advance | One tube, possibly spanning many HC intervals |

These are local uniqueness statements inside the validated regions.
They do not count all the solutions of the system.

## Direct tracking

1. At the current time, refine the point and validate a box using a
   [Krawczyk test](krawczyk-test.md). After an advance, check that the
   refined box identifies the same root as the previous endpoint.
2. Estimate the tangent using the time derivative of the equations and
   an approximate inverse of the spatial Jacobian. Without a previous
   point, use the tangent line. Otherwise extrapolate the cubic matching
   both points and their tangents.
3. Carry the common time variable through the residual and the Jacobian
   calculation. Enclose the discarded Taylor terms. A shorter trial may
   reuse the model, including its remainder. Accept only a length for
   which the test holds throughout the step.
4. Advance to the new endpoint, or shorten and try again. If node
   refinement fails, adaptive tracking can raise the precision. A chart
   or precision change resets the predictor history.

Thus `statistics.builds` counts Taylor models, while `statistics.trials`
counts lengths tested. Neither counts numerical HC steps.

## A polynomial tube

Take two refined nodes at times ``a<b`` and put ``T(v)=a+(b-a)v``,
where ``0\le v\le 1``. The cubic ``p`` interpolates their positions and
tangents, with the tangents scaled by ``b-a``. Coordinate ``i`` of the
tube is a disk:

```math
x_i=p_i(v)+w_i,\; |w_i|\le r_i .
```

The center is a proposal, not an exact solution. In the [3D view](posteriori/visualization.md)
the black curve is this center; the dots are numerical samples.

![Two moving disks at a certified junction](assets/rouche_join.png)

**Choosing a radius.** First require enough room to contain both
certified endpoint boxes and any required interior boxes. A fast search
proposes one radius per complex coordinate. It can begin with only
the constant, linear and quadratic terms. Success of that search alone
does not approve the tube.

**Checking the tube.** A quadratic matrix polynomial ``A(v)`` interpolates
approximate inverse Jacobians at the ends and middle. If necessary the
solver tries a cubic correction using an additional sample. For the
polynomial backend write

```math
G(v,w)=w-A(v)H(p(v)+w,T(v)),\;
G_i(v,w)=\sum_{\beta} c_{i,\beta}(v)\,w^\beta .
```

Bernstein bounds on the time polynomials, together with bounds for
higher orders, give ``M_{i,\beta}\ge\sup_{0\le v\le1}|c_{i,\beta}(v)|``.
The verifier requires inclusion of the specified boxes and the strict
componentwise inequalities

```math
\sum_\beta M_{i,\beta}\prod_j r_j^{\beta_j}<r_i
\text{ for every }i .
```

All orders count, even if the search deferred them. For example, in one
variable a quadratic term contributes ``M_2 r^2``, not just ``M_2``.
The strict bound puts the image of the closed polydisk inside its
interior. On a boundary face the corresponding component of ``G`` is
strictly smaller than the modulus of that component of ``w``. This is
the Rouché comparison with the identity for ``w-G=A H``. The linear
bound also makes ``A H_x`` at the center invertible, so multiplication
by ``A`` does not introduce roots. The result is one simple root per
time slice in the tube. [Rational circuits](posteriori/rational.md)
need an additional check for every reciprocal.

## Coarsening and subdivision

Consider a trace with nodes `a, b, c, d`. If a trial from `a` to `d`
fails, the controller can try a shorter span ending at an existing node.
No new point has been inserted. Only a failure between **adjacent**
nodes can require a new certified midpoint.

```text
Start at the first node.
While the target has not been reached:
    Choose the nearest future node to the target (ties go left).
    Try one tube, including the required node boxes.
    If accepted: advance and propose twice the accepted span.
    If rejected with interior nodes: halve the span, capped at the previous node, and retry.
    Otherwise: certify a midpoint and cover both halves recursively.
               Stop if the depth limit or an unresolved node prevents this.
               On success, propose the original adjacent span for the next trial.
Check the first root, every link and the final time.
```

The serial controller starts with a proposed span of `0.1` in the original
time coordinate. With `coarsen=false` it always chooses the next mesh node.
A quadratic and a cubic inverse tried on the same pair count as **one**
candidate. For a single completed serial affine pass, each inserted midpoint
adds two child trials. Thus if `B` tubes were accepted, `D` midpoints inserted
and `W` nonadjacent candidates rejected, the trial count is `B + D + W`.
Count discarded parallel trials and any initial affine attempt before a
projective retry separately.

`coarsen=false` and `max_depth=0` control different branches of this
procedure. Try them on [one fixed trace](posteriori/low-level.md).
Under `node_policy=:eager` the merged tube must include the refined
interior nodes. Under the default `:lazy` policy, skipped samples are not part of the claim.

## Why links matter

Adjacent tubes in one chart share an isolated boundary root. The root
lies in both end sections, so uniqueness connects the two pieces. Mere
overlap of projections would not suffice. A [chart change](posteriori/projective.md)
requires a containment check after changing coordinates.

Generating a chain involves proposals, rejections and sometimes extra
nodes. [Replay](posteriori/certificates.md) instead checks a specified
chain against the supplied problem and start, without choosing another
partition or searching for new radii.
