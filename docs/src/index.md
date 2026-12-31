# NIfTI.jl

NIfTI.jl reads NIfTI-1 and NIfTI-2 files (`.nii`, `.nii.gz`, `.hdr`/`.img`) and writes them as
`.nii` or `.nii.gz`.

## Reading

```@example usage
using NIfTI
path = joinpath(tempdir(), "example.nii.gz")
niwrite(path, NIVolume(rand(Float32, 4, 5, 6); voxel_size=(2, 2, 3)))  # hide

vol = niread(path)  # gzip is detected from the file
size(vol), voxel_size(vol.header)
```

`vol.header` holds the header, `vol.extensions` the extensions and `vol.raw` the data as stored.
Indexing `vol[...]` returns values scaled by `scl_slope` and `scl_inter`; `vol.raw[...]` returns
them unscaled. For an uncompressed `.nii`, `niread(path; mmap=true)` maps the data instead of
reading it.

## Orientation

```@example usage
getaffine(vol)  # voxel indices (from 0) to world coordinates in mm
```

`setaffine(vol.header, A)` sets the sform to `A` and the qform to match it.

## Writing

```@example usage
data = rand(Int16, 4, 5, 6)
out = NIVolume(data; voxel_size=(1.5, 1.5, 2))
niwrite(path, out)
niread(path).raw == data
```

The `NIVolume` constructor takes the header fields as keywords; `nifti2=true` writes a NIfTI-2
header.
