function _variety_seed_items(variety::AlgebraicVarietySystem, start)
    starts = (!isempty(start) && first(start) isa AbstractVector) ? start : (start,)
    return [
        (anchor = _as_acb_vector(variety.system.CC, s), direction_index = nothing, direction_sign = 1)
        for s in starts
    ]
end

function _process_variety_candidate(
    variety::AlgebraicVarietySystem,
    item;
    tangent_radius,
    normal_radius,
    normal_rho,
    tangent_rho,
    rank_tol,
    min_radius,
    min_tangent_radius,
    max_radius,
    max_tangent_radius,
    tangent_growth_factor,
    radius_shrink_factor,
    max_refinement_iter,
    newton_tol,
    max_newton_steps,
    facet_anchor_scale,
)
    normal_box = refine_moore_box(
        variety,
        item.anchor,
        normal_radius;
        rho=normal_rho,
        rank_tol=rank_tol,
        min_radius=min_radius,
        max_radius=max_radius,
        growth_factor=2.0,
        radius_shrink_factor=radius_shrink_factor,
        max_iter=max_refinement_iter,
        newton_tol=newton_tol,
        max_newton_steps=max_newton_steps,
    )

    normal_box.success || return (status = :rejected, box = nothing, neighbors = ())

    anchor = normal_box.center
    frame = normal_box.frame
    rn = normal_box.normal_radius
    h = Float64(tangent_radius)
    tangent_offsets, tangent_radii = _step_tangent_data(frame, h, item.direction_index, item.direction_sign)
    tangent_passed, tangent_norm = krawczyk_test(variety, anchor, frame, tangent_offsets, tangent_radii, rn; rho=tangent_rho)
    while !tangent_passed && h > min_tangent_radius
        h *= radius_shrink_factor
        tangent_offsets, tangent_radii = _step_tangent_data(frame, h, item.direction_index, item.direction_sign)
        tangent_passed, tangent_norm = krawczyk_test(variety, anchor, frame, tangent_offsets, tangent_radii, rn; rho=tangent_rho)
    end
    tangent_passed || return (status = :rejected, box = nothing, neighbors = ())

    while tangent_growth_factor * h <= max_tangent_radius
        h_next = tangent_growth_factor * h
        offsets_next, radii_next = _step_tangent_data(frame, h_next, item.direction_index, item.direction_sign)
        grown, grown_norm = krawczyk_test(variety, anchor, frame, offsets_next, radii_next, rn; rho=tangent_rho)
        grown || break
        h = h_next
        tangent_offsets, tangent_radii = offsets_next, radii_next
        tangent_norm = grown_norm
    end

    box = VarietyBox(
        _tangent_midpoint(anchor, frame, tangent_offsets),
        frame,
        isempty(tangent_radii) ? 0.0 : maximum(tangent_radii),
        rn,
        tangent_norm,
        true,
    )
    return (
        status = :accepted,
        box = box,
        neighbors = _neighbor_candidates(box; facet_anchor_scale=facet_anchor_scale),
    )
end

"""
    certified_variety_approximation(variety, start; kwargs...) -> VarietyApproximation

Build a small certified paving of an algebraic variety starting from one or more
seed points.

# Options

- `max_boxes=100`: maximum accepted boxes.
- `tangent_radius=0.1`: initial tangent radius.
- `normal_radius=tangent_radius`: initial normal radius.
- `normal_rho=1/8`: Krawczyk threshold for normal refinement.
- `tangent_rho=7/8`: Krawczyk threshold for tangent-box validation.
- `rank_tol=1e-10`: Jacobian rank threshold.
- `min_radius=1e-12`, `min_tangent_radius=min_radius`: minimum allowed radii.
- `max_radius=1.0`, `max_tangent_radius=max_radius`: maximum allowed radii.
- `tangent_growth_factor=2.0`: growth factor when expanding tangent radii.
- `radius_shrink_factor=0.5`: shrink factor after failed refinement.
- `max_refinement_iter=20`: maximum local radius adjustment attempts.
- `newton_tol=1e-24`, `max_newton_steps=10`: center polishing controls.
- `facet_anchor_scale=1.0`: scale used to generate neighboring candidate anchors.
- `overlap_factor=0.75`: distance threshold for skipping overlapping boxes.
- `threading=false`, `ntasks=Threads.nthreads()`: process batches concurrently.

# Example

```julia
@variables x y z;
CC = AcbField(128);
surface = variety_system([x^2 + y^2 + z^2 - 1], [x, y, z]; CCRing=CC);
approx = certified_variety_approximation(
    surface,
    [CC(1), CC(0), CC(0)];
    tangent_radius=1e-3,
    normal_radius=1e-3,
    max_boxes=5,
)
length(approx.boxes)
```
"""
function certified_variety_approximation(
    variety::AlgebraicVarietySystem,
    start;
    max_boxes=100,
    tangent_radius=0.1,
    normal_radius=tangent_radius,
    normal_rho=1/8,
    tangent_rho=7/8,
    rank_tol=1e-10,
    min_radius=1e-12,
    min_tangent_radius=min_radius,
    max_radius=1.0,
    max_tangent_radius=max_radius,
    tangent_growth_factor=2.0,
    radius_shrink_factor=0.5,
    max_refinement_iter=20,
    newton_tol=1e-24,
    max_newton_steps=10,
    facet_anchor_scale=1.0,
    overlap_factor=0.75,
    threading=false,
    ntasks=Base.Threads.nthreads(),
)
    max_boxes >= 0 || throw(ArgumentError("max_boxes must be nonnegative."))
    thread_count = _thread_count(threading, ntasks)
    boxes = VarietyBox[]
    queue = NamedTuple{(:anchor, :direction_index, :direction_sign), Tuple{Vector{AcbFieldElem}, Union{Nothing, Int}, Int}}[]
    append!(queue, _variety_seed_items(variety, start))
    attempted = 0
    rejected = 0
    skipped_overlap = 0

    while !isempty(queue) && length(boxes) < max_boxes
        batch_size = thread_count > 1 ? min(length(queue), max(thread_count, max_boxes - length(boxes))) : 1
        batch = [popfirst!(queue) for _ in 1:batch_size]
        attempted += length(batch)
        results = Vector{Any}(undef, length(batch))
        if thread_count > 1 && length(batch) > 1
            chunks = _thread_chunks(batch, thread_count)
            Base.Threads.@sync for chunk in chunks
                Base.Threads.@spawn begin
                    for pos in chunk
                        results[pos] = _process_variety_candidate(
                            variety,
                            batch[pos];
                            tangent_radius=tangent_radius,
                            normal_radius=normal_radius,
                            normal_rho=normal_rho,
                            tangent_rho=tangent_rho,
                            rank_tol=rank_tol,
                            min_radius=min_radius,
                            min_tangent_radius=min_tangent_radius,
                            max_radius=max_radius,
                            max_tangent_radius=max_tangent_radius,
                            tangent_growth_factor=tangent_growth_factor,
                            radius_shrink_factor=radius_shrink_factor,
                            max_refinement_iter=max_refinement_iter,
                            newton_tol=newton_tol,
                            max_newton_steps=max_newton_steps,
                            facet_anchor_scale=facet_anchor_scale,
                        )
                    end
                end
            end
        else
            results[1] = _process_variety_candidate(
                variety,
                batch[1];
                tangent_radius=tangent_radius,
                normal_radius=normal_radius,
                normal_rho=normal_rho,
                tangent_rho=tangent_rho,
                rank_tol=rank_tol,
                min_radius=min_radius,
                min_tangent_radius=min_tangent_radius,
                max_radius=max_radius,
                max_tangent_radius=max_tangent_radius,
                tangent_growth_factor=tangent_growth_factor,
                radius_shrink_factor=radius_shrink_factor,
                max_refinement_iter=max_refinement_iter,
                newton_tol=newton_tol,
                max_newton_steps=max_newton_steps,
                facet_anchor_scale=facet_anchor_scale,
            )
        end

        for result in results
            length(boxes) >= max_boxes && break
            if result.status !== :accepted
                rejected += 1
                continue
            end
            box = result.box
            if _is_near_existing_box(box.center, boxes; overlap_factor=overlap_factor)
                skipped_overlap += 1
                continue
            end

            push!(boxes, box)
            append!(queue, result.neighbors)
        end
    end

    return VarietyApproximation(boxes, attempted, rejected, skipped_overlap, max_boxes)
end
