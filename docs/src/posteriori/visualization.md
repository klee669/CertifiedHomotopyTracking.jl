# Visualizing Rouché tubes

Pass the **posteriori result** to `export_path_tikz` to draw the accepted
tubes. At each time the center moves along a cubic curve; the radius of
each complex coordinate is constant within a tube. The **solid black curve** is the
cubic Hermite centerline, not the exact solution. **Black dots** mark
the numerical HC samples when `show_trace=true`.

![Two certified tubes with disk sections meeting at the first boundary](../assets/rouche_join.png)

[First junction, 3D (PDF)](../assets/rouche_join.pdf) |
[Full path, 3D (PDF)](../assets/rouche_disks.pdf)

In this zoom, the only HC sample is at the junction. The two ends of
the picture are cuts through the tubes, not additional samples.

## Time and one complex coordinate

```@repl posteriori_visualization
using CertifiedHomotopyTracking
@variables x y;
F = [x^2 + 3*y - 4, y^2 + 3];
G = [x^2 - 1, y^2 - 1];
H = straight_line_homotopy(F, G, [x, y]; precision=128, gamma=0.5+0.5im);
cert = certify_posteriori(H, [1,-1]; max_depth=6);
cert.success, cert.total_boxes
[(e.a.t, e.b.t, e.r[1]) for e in cert.tubes]
join_time = Float64(cert.tubes[1].b.t)
window = (join_time-0.006, join_time+0.006);
export_path_tikz(cert, "join.tex"; geometry=:tubes, tspan=window,
    axes=(:t, 1, (1,:imag)), show_trace=true, color="teal",
    width=13, depth=9, height=5, show_bounds=false)
export_path_tikz(cert, "disks.tex"; geometry=:tubes,
    axes=(:t, 1, (1,:imag)), show_trace=true, color="teal", show_bounds=false)
```

The detail shows the first two tubes meeting at the same time. The
`tspan` option restricts their cubics to the displayed interval. It
does not recertify the path, change the partition or enlarge the radii.

Here the cross section is a disk in the complex plane of `x[1]`.
The rings mark the start, middle and end of each visible segment. Perspective
and unequal axis scales can make circles look elliptical. Neighboring
tubes may have different radii at the same certified boundary root.

```@setup posteriori_visualization
@assert success(cert) && cert.total_boxes == length(path_boxes(cert))
detail = read("join.tex", String)
@assert count(" .. controls ", detail) == 10
@assert count("circle[radius=", detail) == 1 && !occursin("dotted", detail)
disks = read("disks.tex", String)
@assert count(" .. controls ", disks) == 5 * cert.total_boxes
@assert count("circle[radius=", disks) == length(cert.hc_trace.trace)
@assert !occursin("dotted", disks)
```

### Optional HC interpolation

Set `connect_trace=true` to show the samples **and** a dotted line between
them. This numerical interpolant can leave the tube. The solid Hermite
centerline is unchanged.

```@repl posteriori_visualization
export_path_tikz(cert, "joined_samples.tex"; geometry=:tubes, tspan=window,
    axes=(:t, 1, (1,:imag)), connect_trace=true, color="teal",
    width=13, depth=9, height=5, show_bounds=false)
```

![The dotted HC interpolant leaves the smaller tube; the solid centerline stays inside](../assets/rouche_joined_samples.png)

[Same junction with dotted interpolation (PDF)](../assets/rouche_joined_samples.pdf)

```@setup posteriori_visualization
connected = read("joined_samples.tex", String)
@assert count("circle[radius=", connected) == 1 && occursin("densely dotted", connected)
```

## Time and one real component

```@repl posteriori_visualization
export_path_tikz(cert, "detail.tex"; axes=(:t, 1), tspan=window, color="teal", show_trace=true)
export_path_tikz(cert, "ribbons.tex"; axes=(:t, 1), color="teal", show_trace=true)
```

![Zoomed time projection of the first two certified tubes](../assets/rouche_detail.png)

[First junction, 2D (PDF)](../assets/rouche_detail.pdf) |
[Full path, 2D (PDF)](../assets/rouche_ribbons.pdf)

The two boundaries are the real part of the cubic plus and minus the
certified radius. The radii are not enlarged for display. The TikZ
coordinates are rounded for plotting; use the certificate for verification.

```@setup posteriori_visualization
ribbons = read("ribbons.tex", String)
@assert count(" .. controls ", ribbons) == 3 * cert.total_boxes
@assert count("circle[radius=", ribbons) == length(cert.hc_trace.trace)
@assert !occursin(" rectangle ", ribbons)
```

![Full time projection of all four tubes](../assets/rouche_ribbons.png)

## Time and two different coordinates

The projection `(t, Re(x[1]), Im(x[2]))` combines two independent
disks. Here the moving sections are rectangles, not circles.

```@repl posteriori_visualization
export_path_tikz(cert, "posteriori_visualization.tex";
    axes=(:t, (1,:real), (2,:imag)), connect_trace=true)
```

Alternatively, generate the file in the same call:

```@example posteriori_visualization
with_plot = certify_posteriori(H, [1,-1]; trace=cert.hc_trace, max_depth=6,
    visualize="with_trace.tex",
    visualize_options=(; axes=(:t, 1, (2,:imag)), geometry=:tubes, connect_trace=true))
@assert success(with_plot) && isfile("with_trace.tex") # hide
@assert read("with_trace.tex") == read("posteriori_visualization.tex") # hide
with_plot.total_boxes
```

## Rectangular outer bounds

For the old box view use `geometry=:boxes` or export `path_boxes(cert)`.
Each box encloses a whole time interval, so it loses the correlation
between the center and time. The default `geometry=:auto` uses boxes
for direct paths, non-affine charts, spatial-only projections and modulus
axes. Use `geometry=:tubes` to require tube geometry instead of falling
back. OBJ export always uses boxes.

```@repl posteriori_visualization
length(path_boxes(cert))
export_path_tikz(cert, "boxes.tex"; geometry=:boxes, axes=(:t, 1))
```

```@setup posteriori_visualization
@assert count(" rectangle ", read("boxes.tex", String)) == cert.total_boxes
```

[Archived box projection (PDF)](../assets/posteriori_visualization.pdf)
