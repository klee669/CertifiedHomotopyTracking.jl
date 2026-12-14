# [Visualization](@id visualization)

For [Rouché tubes](posteriori/visualization.md), pass the full
`certify_posteriori` result to `export_path_tikz`. For example,
`axes=(:t,1,(1,:imag))` displays moving disks. A solid black curve follows the
Hermite centerline. Use `show_trace=true` to mark HC samples with dots or
`connect_trace=true` to also draw their dotted linear interpolation.
Passing only the boxes loses the cubic centers and the radii.

![Detail of two posteriori tubes at their shared endpoint](assets/rouche_join.png)

[Open the detail (PDF)](assets/rouche_join.pdf) |
[Full path (PDF)](assets/rouche_disks.pdf)

## Keep or export direct steps

`track_path` normally discards the boxes. Use `store_boxes=true` to keep
them for later, `visualize=true` to prepare a plot, or a filename such
as `visualize="path.tex"` to export while tracking. An existing result
without boxes cannot recover the steps from its endpoint.

```@repl visualization_api_example
using CertifiedHomotopyTracking
@variables x y;
F = [x^2 + y - 2, y^2 + x - 2];
G = [x^2 - 1, y^2 - 1];
H = straight_line_homotopy(F, G, [x, y]; precision=128, gamma=1+im);
res = track_path(H, [1, 1]; visualize=true);

length(path_boxes(res))
filename = "path.tex";
export_path_tikz(res, filename; axes=(:t, 1)) == filename
```

```@setup visualization_api_example
@assert success(res) && !isempty(path_boxes(res))
@assert length(path_boxes(res)) == res.accepted_steps && isfile(filename)
```

## Choose the projection

The entries in `axes` specify the horizontal, vertical and optional
third axes, in that order. Integer indices are one-based and refer to
the variable order in the system. The default TikZ projection is
`(:t, 1)`, i.e. time against the real part of the first coordinate.

```@repl visualization_api_example
export_path_tikz(res, "xy.tex"; axes=(1,2))
export_path_tikz(res, "complex.tex"; axes=(:t, 1, (1,:imag)))
export_path_obj(res, "path.obj"; axes=(:t, 1, (1,:imag)))
```

```@setup visualization_api_example
@assert all(f -> isfile(f) && filesize(f) > 0, ("xy.tex","complex.tex","path.obj"))
```

TikZ writes a standalone document by default; use `standalone=false` for
a fragment. OBJ requires three axes. For a nonconstant path and an HC
overlay, see [Visualizing posteriori tubes](posteriori/visualization.md).

```@docs
PathBox
PathVisualization
path_boxes
export_path_tikz
export_path_obj
```
