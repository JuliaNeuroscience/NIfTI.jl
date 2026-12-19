module NIfTIMakieExt

using NIfTI: NIfTI, NIVolume, voxel_size
using Makie: Makie, (..)

# Voxel centres along each voxel axis in mm, starting at 0 like voxel indices in the affine;
# a voxel size that is not positive is taken as 1 in the units of the header
function centres(vol::NIVolume)
    vs = voxel_size(vol.header)
    unit = NIfTI.to_spatial_multiplier(Float32, vol.header.xyzt_units)
    return ntuple(i -> (0:size(vol, i)-1) .* (vs[i] > 0 ? Float32(vs[i]) : unit), 3)
end

data(vol::NIVolume{<:Real,3}) = Array{Float32}(vol)
data(::NIVolume{<:Complex}) =
    error("Makie cannot plot complex data; plot abs.(vol) or angle.(vol)")

function Makie.convert_arguments(P::Makie.VolumeLike, vol::NIVolume{<:Number,3})
    # volume and contour take the outer edges of the voxel grid
    edges = map(c -> (first(c) - step(c) / 2)..(last(c) + step(c) / 2), centres(vol))
    return Makie.convert_arguments(P, edges..., data(vol))
end

Makie.convert_arguments(P::Type{<:Makie.VolumeSlices}, vol::NIVolume{<:Number,3}) =
    Makie.convert_arguments(P, centres(vol)..., data(vol))

end
