NIfTI.jl
=======

[![Build Status](https://travis-ci.org/JuliaIO/NIfTI.jl.svg?branch=master)](https://travis-ci.org/JuliaIO/NIfTI.jl?branch=master)

## Usage

To read a NIfTI file:

```julia
using NIfTI
ni = niread("my.nii")
ni = niread("my.nii.gz") # gzipped NIfTI files are detected automatically
```

The header is in `nii.header`; NIfTI extensions are in `nii.extensions`; the raw
volume is in `nii.raw`.

To mmap the NIfTI file:

```julia
ni = niread("my.nii", mmap=true)
```

Add `mode="r+"` to write changes of `ni.raw` to the file. To create a volume that does not fit into
memory, write zeros, for example with [FillArrays.jl](https://github.com/JuliaArrays/FillArrays.jl),
and fill the file afterwards:

```julia
using FillArrays
niwrite("large.nii", NIVolume(Zeros{Float32}(512, 512, 300, 200)))
ni = niread("large.nii", mmap=true, mode="r+")
ni.raw[:, :, :, 1] .= 1
```

Do not `niwrite` a memory-mapped volume to its own file, because this can destroy the data.

To read only the header, also of a gzipped file:

```julia
header = niread("my.nii.gz", NIfTI.NIfTIHeader)
```

To get the TR and voxel size:
```julia
vsize = voxel_size(ni.header)    # In mm
tr = time_step(ni.header)        # In ms
```

To get the value of the volume along a given dimension:
```julia
d = vox(ni, x, y, z, t)       # Scaled by slope and intercept given in header, zero-based indexes
d = ni[x, y, z, t]            # Scaled by slope and intercept given in header, one-based indexes
d = ni.raw[x, y, z, t]        # Unscaled, one-based indexes
```
Colons works everywhere, even with `vox`

To write a volume:
```julia
niwrite("my.nii", ni)
```

To write a result with the position and voxel size of the volume it was computed from:
```julia
niwrite("result.nii", NIVolume(result, ni))
```

It is also possible to construct a new volume from scratch; see the
`NIVolume` constructor in the source for documentation.
