# Built with `juliac --trim=safe` in CI, which fails on dynamic dispatch in the paths this program
# reaches: the NIVolume constructor, niwrite, reading the header and extensions, the typed niread,
# getaffine and orientation.
using NIfTI

const AFFINE = Float32[0 0 2 -2; -3 0 0 3; 0 -4 0 4]

function check(path::String, data::Array{T,3}, nifti2::Bool, quatern_d::Float32) where {T}
    ext = NIfTI.NIfTIExtension(Int32(6), Vector{UInt8}(codeunits("trim check")))
    vol = NIVolume(data, [ext]; quatern_d=quatern_d, orientation=AFFINE, nifti2=nifti2)
    niwrite(path, vol)

    io = NIfTI.niopen(path, "r")
    hdr, _ = NIfTI.read_header(io)
    exts = NIfTI.read_extensions(io, hdr.vox_offset - hdr.sizeof_hdr - 4)
    close(io)

    ok = hdr.sizeof_hdr == (nifti2 ? 540 : 348) && hdr.dim[2:4] == size(data) &&
         hdr.qform_code == 1 && hdr.sform_code == 1 && length(exts) == 1 && exts[1].ecode == 6 &&
         getaffine(hdr)[1:3, :] == AFFINE && getaffine(vol)[1:3, :] == AFFINE &&
         getaffine(Float64, vol)[1:3, :] == AFFINE &&
         NIfTI.orientation(hdr) == (:anterior, :superior, :left)
    ok &= niread(path, NIfTI.NIfTIHeader).dim == hdr.dim
    ok &= NIfTI.NIfTI1Header(hdr).dim == hdr.dim && copy(hdr).dim == hdr.dim
    # the volume type is stated by the caller, with more dimensions than the file has
    read = niread(path, NIVolume{ComplexF32,5})
    ok &= size(read) == (size(data)..., 1, 1) && vec(read.raw) == vec(data) && read[2, 1, 1, 1, 1] == data[2]
    ok &= getaffine(NIVolume(Float32.(real.(data)), vol)) == getaffine(vol)
    println(Core.stdout, path, ok ? ": OK" : ": FAIL")
    return ok
end

function (@main)(ARGS)
    dir = isempty(ARGS) ? "." : ARGS[1]
    # a qform parameter known only at run time, so the method 2 path of NIVolume is compiled too
    qd = Float32(length(ARGS))
    ok = check(joinpath(dir, "trim.nii"), reshape(ComplexF32.(1:24), 2, 3, 4), true, qd) &
         check(joinpath(dir, "trim.nii.gz"), reshape(Int16.(1:24), 2, 3, 4), false, 0.0f0) &
         check(joinpath(dir, "mask.nii"), reshape(Bool[isodd(i) for i in 1:24], 2, 3, 4), false, 0.0f0)
    return ok ? 0 : 1
end
