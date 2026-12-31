# Reads the files in the folder ARGS[1] and writes two files for each to the folder ARGS[2]: the volume
# as it was read, and a new volume with its scaled values and affine matrix.
using NIfTI

src, dst = ARGS
for name in filter(!endswith(".img"), readdir(src))
    file = joinpath(src, name)
    vol = niread(file)
    niwrite(joinpath(dst, name * ".nii"), vol)
    typed = niread(file, NIVolume{ComplexF64,ndims(vol)})
    values = NIVolume(ComplexF64.(typed); orientation=Float32.(getaffine(typed)[1:3, :]),
                      nifti2=startswith(name, "n2"))
    niwrite(joinpath(dst, name * "-values.nii.gz"), values)
end
