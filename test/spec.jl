# Rules of nifti1.h and nifti2.h, checked on the bytes of a written single-file NIfTI without
# using the package's own header code. Returns the rules the file breaks.
const SPEC_BITPIX = Dict(1 => 1, 2 => 8, 4 => 16, 8 => 32, 16 => 32, 32 => 64, 64 => 64, 128 => 24,
    256 => 8, 512 => 16, 768 => 32, 1024 => 64, 1280 => 64, 1536 => 128, 1792 => 128, 2048 => 256,
    2304 => 32)

function spec_violations(bytes::Vector{UInt8})
    at(T, off) = ltoh(reinterpret(T, bytes[off+1:off+sizeof(T)])[1])
    v = String[]
    check(ok, msg) = ok || push!(v, msg)
    length(bytes) >= 4 || return ["file has $(length(bytes)) bytes"]
    sz = at(Int32, 0)
    sz in (348, 540) || return ["sizeof_hdr is $sz"]
    length(bytes) >= sz + 4 || return ["file has $(length(bytes)) bytes, header and extender $(sz + 4)"]
    n2 = sz == 540
    I, F, C = n2 ? (Int64, Float64, Int32) : (Int16, Float32, Int16)
    o = n2 ? (magic=4, datatype=12, bitpix=14, dim=16, pixdim=104, vox_offset=168, qform=344,
              sform=348, quatern=352, slice_code=496, xyzt_units=500) :
             (magic=344, datatype=70, bitpix=72, dim=40, pixdim=76, vox_offset=108, qform=252,
              sform=254, quatern=256, slice_code=122, xyzt_units=123)
    magic = n2 ? UInt8[0x6e, 0x2b, 0x32, 0x00, 0x0d, 0x0a, 0x1a, 0x0a] : UInt8[0x6e, 0x2b, 0x31, 0x00]
    check(bytes[o.magic+1:o.magic+length(magic)] == magic, "magic is not that of a single file")

    dim = [at(I, o.dim + k * sizeof(I)) for k in 0:7]
    check(1 <= dim[1] <= 7, "dim[0] is $(dim[1])")
    nd = clamp(dim[1], 0, 7)
    check(all(>=(1), dim[2:nd+1]), "dim[1:dim[0]] is $(dim[2:nd+1])")
    dt, bp = at(Int16, o.datatype), at(Int16, o.bitpix)
    check(get(SPEC_BITPIX, dt, -1) == bp, "bitpix $bp does not match datatype $dt")

    # the data start after the header, the 4-byte extender and the extensions, at a multiple of 16
    raw = at(n2 ? Int64 : Float32, o.vox_offset)
    isinteger(raw) && 0 <= raw <= typemax(Int32) || return push!(v, "vox_offset is $raw")
    voxoff = Int(raw)
    check(voxoff >= sz + 4 && voxoff % 16 == 0, "vox_offset is $voxoff")
    check(bytes[sz+1] in (0, 1), "extension[0] is $(bytes[sz+1])")
    p = sz + 4
    if bytes[sz+1] == 1
        check(voxoff > sz + 4, "extension[0] is 1 without an extension")
        while p + 8 <= min(voxoff, length(bytes))
            es = at(Int32, p)
            check(es >= 16 && es % 16 == 0, "esize is $es")
            es >= 16 || break
            p += es
        end
    end
    check(p == voxoff, "extensions end at byte $p, vox_offset is $voxoff")
    nbytes = cld(prod(Int.(dim[2:nd+1])) * bp, 8)
    check(length(bytes) >= voxoff + nbytes, "file has $(length(bytes)) bytes, header and data $(voxoff + nbytes)")

    qc, sc = at(C, o.qform), at(C, o.sform)
    check(0 <= qc <= 5 && 0 <= sc <= 5, "qform_code $qc, sform_code $sc")
    pixdim = [at(F, o.pixdim + k * sizeof(F)) for k in 0:7]
    if qc > 0
        check(pixdim[1] in (-1, 1), "qform without qfac of -1 or 1: pixdim[0] is $(pixdim[1])")
        q = [at(F, o.quatern + k * sizeof(F)) for k in 0:2]
        check(sum(abs2, q) <= 1 + 1e-6, "quaternion b, c, d longer than 1")
    end
    check(all(>(0), pixdim[2:min(nd, 3)+1]), "voxel sizes $(pixdim[2:4]) not positive")
    sl, un = at(n2 ? Int32 : UInt8, o.slice_code), at(n2 ? Int32 : UInt8, o.xyzt_units)
    check(0 <= sl <= 6, "slice_code is $sl")
    check(0 <= un <= 0x3f && un & 0x07 in 0:3 && un & 0x38 in (0, 8, 16, 24, 32, 40, 48),
          "xyzt_units is $un")
    return v
end

function spec_violations(vol::NIVolume, gz::Bool)
    path = joinpath(mktempdir(), gz ? "spec.nii.gz" : "spec.nii")
    niwrite(path, vol)
    bytes = read(path)
    return spec_violations(gz ? transcode(GzipDecompressor, bytes) : bytes)
end

@testset "written files follow the specification" begin
    # every element type; dimensions and compression do not depend on it
    for T in (UInt8, Int8, Int16, UInt16, Int32, UInt32, Int64, UInt64, Float32, Float64,
              ComplexF32, ComplexF64, Bool), nifti2 in (false, true)
        @test spec_violations(NIVolume(rand(T, 2, 3, 4); nifti2=nifti2), false) == String[]
    end
    for T in (Float32, Bool), sz in ((5,), (2, 3, 4), (2, 3, 4, 2)), nifti2 in (false, true), gz in (false, true)
        @test spec_violations(NIVolume(rand(T, sz...); nifti2=nifti2), gz) == String[]
    end
    for nifti2 in (false, true)
        vol = NIVolume(rand(Bool, 2, 3, 4); nifti2=nifti2)
        vol.header.datatype = 1 # one bit per voxel
        @test spec_violations(vol, false) == String[]
    end
    exts = ([NIfTI.NIfTIExtension(Int32(6), UInt8[1, 2, 3])],
            [NIfTI.NIfTIExtension(Int32(4), rand(UInt8, 20)), NIfTI.NIfTIExtension(Int32(6), UInt8[])])
    for ext in exts, nifti2 in (false, true)
        @test spec_violations(NIVolume(rand(Float32, 2, 3, 4), ext; nifti2=nifti2), false) == String[]
    end
    A = Float32[0 -2.5 0 5; 2 0 0 6; 0 0 3 7]
    for kw in ((orientation=A,), (orientation=A, qfac=-1.0f0, quatern_d=1), (quatern_d=1, qoffset_x=2),
               (voxel_size=(1, 2, 3),),
               (time_step=2, xyzt_units=Int8(10)), (slice_code=Int8(1), dim_info=(1, 2, 3)))
        for nifti2 in (false, true)
            @test spec_violations(NIVolume(rand(Int16, 2, 3, 4, 2); nifti2=nifti2, kw...), false) == String[]
        end
    end
    # the checks themselves catch broken files
    function broken(off, val, rule, nifti2)
        path = joinpath(mktempdir(), "broken.nii")
        niwrite(path, NIVolume(rand(Float32, 2, 3, 4); orientation=A, nifti2=nifti2))
        bad = read(path)
        bad[off+1:off+length(val)] = val
        return any(startswith(rule), spec_violations(bad))
    end
    f32(x) = reinterpret(UInt8, [Float32(x)])
    i32(x) = reinterpret(UInt8, [Int32(x)])
    for (off, val, rule) in ((72, UInt8[16, 0], "bitpix"), (108, f32(356), "vox_offset"), (108, f32(352.5), "vox_offset"),
                             (344, UInt8[0x6e, 0x69, 0x31, 0x00], "magic"), (40, UInt8[9, 0], "dim[0]"),
                             (76, f32(0), "qform without qfac"), (348, UInt8[1], "extension[0]"),
                             (123, UInt8[0x40], "xyzt_units"))
        @test broken(off, val, rule, false)
    end
    for (off, val, rule) in ((104, reinterpret(UInt8, [0.0]), "qform without qfac"), (344, i32(7), "qform_code"),
                             (496, i32(7), "slice_code"), (500, i32(0x112), "xyzt_units"))
        @test broken(off, val, rule, true)
    end
    @test spec_violations(UInt8[]) == ["file has 0 bytes"]
end
