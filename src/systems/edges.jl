_point_precision(p) = !isempty(p) && first(p) isa AcbFieldElem ? precision(parent(first(p))) : 256

"""Specialize an edge once, converting Julia numbers directly into the working field."""
function make_edge_system(compiled::CompiledHomotopy, p::AbstractVector, q::AbstractVector,
                          constants=AcbFieldElem[]; precision=_point_precision(p),
                          patch_vector=AcbFieldElem[], source=compiled.source)
    length(p) == length(q) || throw(DimensionMismatch("different edge dimensions"))
    C = AcbField(precision)
    convert_point(x) = _convert_fixed_const_values(C,x)
    return SpecializedHomotopy(compiled, convert_point(p), convert_point(q), convert_point(constants);
                               patch_vector=convert_point(patch_vector), source)
end
