# Viewing

## Makie

[Makie](https://docs.makie.org) plots an `NIVolume` once it is converted to an array; `Array(vol)`
applies `scl_slope` and `scl_inter`. Axes in mm along the voxel axes come from the voxel sizes in
the header. Orientation and the origin of the affine are not applied here.

```@example viewing
using NIfTI, CairoMakie

# A synthetic phantom: a shell around a core, on anisotropic 2 x 2 x 3 mm voxels
r(i, j, k) = hypot((i - 32) / 25, (j - 32) / 20, (k - 20) / 15)
data = [r(i, j, k) < 0.5 ? 2 : r(i, j, k) < 1 ? 1 : 0 for i in 1:64, j in 1:64, k in 1:40]
vol = NIVolume(Int16.(data); voxel_size=(2, 2, 3))

# voxel centres in mm along each voxel axis
x, y, z = ((0:n-1) .* d for (n, d) in zip(size(vol), voxel_size(vol.header)))

fig = Figure()
ax = Axis3(fig[1, 1]; aspect=:data, xlabel="mm", ylabel="mm", zlabel="mm")
# slices through the centre, given as voxel indices
volumeslices!(ax, x, y, z, Array(vol); bbox_visible=false, yz_index=32, xz_index=32, xy_index=20)
save("phantom.png", fig); nothing  # hide
```

![Three orthogonal slices through the phantom](phantom.png)

## NiiVue

For interactive viewing in the browser, VS Code or Pluto,
[Niivue.jl](https://github.com/korbinian90/Niivue.jl) shows arrays and NIfTI files in the
[NiiVue](https://github.com/niivue/niivue) WebGL viewer, which applies the orientation in the
header. It is not registered yet:

```julia
using Pkg; Pkg.add(url="https://github.com/korbinian90/Niivue.jl")
using Niivue
niivue("my.nii.gz")
```
