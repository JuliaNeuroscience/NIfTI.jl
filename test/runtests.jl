
using CodecZlib
using NIfTI
using Test
using TranscodingStreams

function extractto(gzname, out)
    open(out, "w") do io_out
        open(gzname, "r") do io_in
            gz = GzipDecompressorStream(io_in)
            write(io_out, read(gz))
        end
    end
end

const TEMP_DIR_NAME = mktempdir()

# empty file test
const EMPTY_NII = joinpath(dirname(@__FILE__), "data/empty.nii.gz")
@test_throws EOFError niread(EMPTY_NII)

# single file storage
const GZIPPED_NII = joinpath(dirname(@__FILE__), "data/example4d.nii.gz")
const NII = joinpath(TEMP_DIR_NAME, "$(tempname()).nii")
extractto(GZIPPED_NII, NII)

# dual file storage
const GZIPPED_HDR = joinpath(dirname(@__FILE__), "data/example4d.hdr.gz")
hdr_stem = joinpath(TEMP_DIR_NAME, tempname())
const HDR = "$hdr_stem.hdr"
const IMG = "$hdr_stem.img"
extractto(GZIPPED_HDR, HDR)
extractto(joinpath(dirname(@__FILE__), "data/example4d.img.gz"), IMG)

function image_tests(fname, mmap)
    img = niread(fname, mmap=mmap)

    # Header
    @test time_step(img.header) == 2000000 # Actually an error in the file AFAIK
    # @test all(isapprox.(voxel_size(img.header), (2.0, 2.0, 2.2)))
    vs1, vs2, vs3 = voxel_size(img.header)
    @test isapprox(vs1, Float32(2.0))
    @test isapprox(vs2, Float32(2.0))
    @test isapprox(vs3, Float32(2.2))
    @test size(img) == (128, 96, 24, 2)

    # Content
    @test img.raw[65, 49, 13, :][:] == [265, 266]
    @test vox(img, 64, 48, 12, :)[:] == [265, 266]
    @test vox(img, 69, 56, 13, :)[:] == [502, 521]

    @assert maximum(img) == maximum(img.raw)

    @test getaffine(img) ≈ [
        -2.0 6.714715653593746e-19 9.081024511081715e-18 117.8551025390625
        6.714715653593746e-19 1.9737114906311035 -0.35552823543548584 -35.72294235229492
        8.25548088896093e-18 0.3232076168060303 2.171081781387329 -7.248798370361328
        0.0 0.0 0.0 1.0
    ]

    @test NIfTI.get_qform(img) ≈ [
        -2.0 7.75482f-26 -6.93824f-27 117.855
        7.75482f-26 1.97371 -0.355528 -35.7229
        6.30749f-27 0.323208 2.17108 -7.2488
        0.0 0.0 0.0 1.0
    ]
    @test NIfTI.orientation(img) == (:right, :posterior, :inferior)
end

image_tests(NII, false)
image_tests(NII, true)
image_tests(HDR, false)
image_tests(HDR, true)
image_tests(GZIPPED_NII, false)
image_tests(GZIPPED_HDR, false)

@testset "Header Field Accessors" begin
    img = niread(GZIPPED_NII)
    @test NIfTI.freqdim(img) == 1
    @test NIfTI.phasedim(img) == 2
    @test NIfTI.slicedim(img) == 3
    @test NIfTI.slice_start(img) == 1
    @test NIfTI.slice_end(img) == 24
    @test NIfTI.slice_duration(img) == 0
end

@test_throws ErrorException niread(GZIPPED_NII; mmap=true)
@test_throws ErrorException niread(GZIPPED_HDR; mmap=true)

# Test writing
const TEMP_FILE = joinpath(TEMP_DIR_NAME, "$(tempname()).nii")
vol = NIVolume()
niwrite(TEMP_FILE, vol)
niread(TEMP_FILE)

const TEMP_GZIPPED_FILE = joinpath(TEMP_DIR_NAME, "$(tempname()).nii.gz")
niwrite(TEMP_GZIPPED_FILE, vol)
niread(TEMP_GZIPPED_FILE)

# Write and read DT_BINARY
const BOOL_WRITE = joinpath(TEMP_DIR_NAME, "$(tempname()).nii")
const BIT_WRITE = joinpath(TEMP_DIR_NAME, "$(tempname()).nii")
mask = rand(Bool, 3, 5, 7) # Array{Bool}
mask_bitarray = BitArray(mask) # BitArray
niwrite(BOOL_WRITE, NIVolume(mask))
niwrite(BIT_WRITE, NIVolume(mask_bitarray))
@test niread(BOOL_WRITE).raw == mask
@test niread(BIT_WRITE).raw == mask_bitarray

# Write and read INT16 volume
const INT16_WRITE = joinpath(TEMP_DIR_NAME, "$(tempname()).nii")
vol_INT16 = rand(Int16, 3, 5, 7) # Array{Int16}
niwrite(INT16_WRITE, NIVolume(vol_INT16))
@test niread(INT16_WRITE).raw == vol_INT16

# Open mmaped file for reading and writing
const WRITE = joinpath(TEMP_DIR_NAME, "$(tempname()).nii")
const VERIFY_WRITE = joinpath(TEMP_DIR_NAME, "$(tempname()).nii")
cp(NII, WRITE)
img = niread(WRITE; mmap=true, mode="r+")
img.raw[1, 1, 1, 1] = 5
img.raw[:, 2, 1, 1] = ones(size(img)[1])
cp(WRITE, VERIFY_WRITE)
@test niread(VERIFY_WRITE)[1, 1, 1, 1] == 5
@test niread(VERIFY_WRITE)[:, 2, 1, 1] == ones(size(img)[1])
# Site is currently down TODO: reintroduce this test when site is up
# Big endian
# const BE = "$(tempname()).nii"
# download("https://nifti.nimh.nih.gov/nifti-1/data/avg152T1_LR_nifti.nii.gz", BE)
img = niread(joinpath(dirname(@__FILE__), "data/avg152T1_LR_nifti.nii.gz"))
@test size(img) == (91, 109, 91)

GC.gc() # closes mmapped files

@test NIfTI._dir2ori(-1.0, 0.0, 0.0,
    0.0, 1.0, 0.0,
    0.0, 0.0, 1.0) == (:right, :posterior, :inferior)

@test NIfTI._dir2ori(1.0, 0.0, 0.0,
    0.0, -1.0, 0.0,
    0.0, 0.0, 1.0) == (:left, :anterior, :inferior)


@test NIfTI._dir2ori(1.0, 0.0, 0.0,
    0.0, -1.0, 0.0,
    0.0, 0.0, -1.0) == (:left, :anterior, :superior)



@testset "NIVolume is read-only through indexing" begin
    vol = NIVolume(Int16[1 2; 3 4]; scl_slope=0.5f0)
    for f in (v -> v[1, 1] = 1, v -> v[1] = 1, v -> v .= 1, v -> fill!(v, 1))
        @test_throws "read-only" f(vol)
    end
    @test vol.raw == Int16[1 2; 3 4]
end

@testset "bitpix matches datatype on write" begin
    # bitpix is the number of bits per voxel as stored, so it has to agree with
    # datatype, for every type NIfTI.jl can write.
    dir = mktempdir()
    expected = Dict(Bool => 1, UInt8 => 8, Int8 => 8, Int16 => 16, UInt16 => 16,
                    Int32 => 32, UInt32 => 32, Int64 => 64, UInt64 => 64,
                    Float32 => 32, Float64 => 64, ComplexF32 => 64, ComplexF64 => 128)
    for (T, bits) in expected
        img = T <: Complex ? rand(T, 4, 4, 2) :
              T === Bool ? rand(Bool, 4, 4, 2) : T.(rand(0:5, 4, 4, 2))
        path = joinpath(dir, "bitpix_$T.nii")
        niwrite(path, NIVolume(img))
        vol = niread(path)
        @test vol.header.bitpix == bits
        @test eltype(vol.raw) === T
        @test vol.raw == img
    end
end

@testset "header serialisation" begin
    # written field by field: the same bytes as the fields concatenated
    fieldbytes(hdr) = vcat([reinterpret(UInt8, [getfield(hdr, f)]) for f in fieldnames(typeof(hdr))]...)
    nifti2 = joinpath(dirname(@__FILE__), "data/example_nifti2.nii.gz")
    for hdr in (niread(GZIPPED_NII).header, niread(nifti2).header, NIVolume(rand(Float32, 4, 3, 2); descrip="described").header)
        io = IOBuffer()
        @test write(io, hdr) == hdr.sizeof_hdr
        @test take!(io) == fieldbytes(hdr)
        # a byte swapped header is recognised as such and reads back as the original
        swapped = NIfTI.byteswap(deepcopy(hdr))
        @test swapped.sizeof_hdr == bswap(hdr.sizeof_hdr)
        write(io, swapped)
        back, was_swapped = read(IOBuffer(take!(io)), typeof(hdr))
        @test was_swapped
        @test all(getfield(back, f) == getfield(hdr, f) for f in fieldnames(typeof(hdr)))
    end
    @test_throws ArgumentError NIVolume(zeros(2, 2); descrip=repeat("x", 81))
    @test_throws ErrorException NIVolume(zeros(2, 2); orientation=zeros(Float32, 4, 4))
    @test NIVolume(zeros(2, 2); orientation=Float32[1 0 0 0; 0 1 0 0; 0 0 1 0]).header.srow_x == (1, 0, 0, 0)
end

@testset "extension codes" begin
    codes = Int32[2:2:34; 38:2:44]
    @test all(NIfTI.ecode_to_int(NIfTI.to_ecode(c)) === c for c in codes)
    @test NIfTI.ecode(NIfTI.NIfTIExtension.(Int32[40, 42, 44], Ref(UInt8[]))) == [:Matlab, :Quantiphyse, :MRS]
    @test NIfTI.to_ecode(Int32(36)) === :Ignore
    @test NIfTI.ecode_to_int(:Ignore) === Int32(0)
end

@testset "header extensions on write" begin
    path, gz = tempname() .* (".nii", ".nii.gz")
    data = rand(ComplexF32, 2, 2, 1, 8)
    payloads = [rand(UInt8, 5), rand(UInt8, 72), collect(UInt8, 1:8), UInt8[]]
    vol = NIVolume(data, [NIfTI.NIfTIExtension(Int32(6), p) for p in payloads])
    niwrite(path, vol)
    niwrite(gz, vol)
    bytes = read(path)
    vox_offset = 348 + 4 + 16 + 80 + 16 + 16
    @test bytes[349:352] == [1, 0, 0, 0]
    @test length(bytes) == vox_offset + sizeof(data)
    for back in (niread(path), niread(gz))
        @test back.header.vox_offset == vox_offset
        @test back.raw == data
        @test length(back.extensions) == length(payloads)
        for (ex, p) in zip(back.extensions, payloads)
            @test ex.ecode == 6
            @test ex.edata[1:length(p)] == p
            @test all(iszero, ex.edata[length(p)+1:end])
            @test (8 + length(ex.edata)) % 16 == 0
        end
    end

    niwrite(path, NIVolume(rand(Float32, 2, 2, 2)))
    @test read(path)[349:352] == [0, 0, 0, 0]
    @test isempty(niread(path).extensions)

    io = IOBuffer()
    @test write(io, [NIfTI.NIfTIExtension(Int32(6), collect(UInt8, 1:8))]) == 20
    @test take!(io) == UInt8[1, 0, 0, 0, 16, 0, 0, 0, 6, 0, 0, 0, 1:8...]
    @test write(IOBuffer(), NIfTI.NIfTIExtension[]) == 4
end

@testset "NIfTI-2 output" begin
    @test voxel_size(niread(joinpath(dirname(@__FILE__), "data/example_nifti2.nii.gz")).header)[1:2] == (2, 2)
    raw = reshape(Float32.(1:24), 2, 3, 4)
    affine = Float32[-2 0 0 10; 0 2 0 20; 0 0 3 30]
    ext = NIfTI.NIfTIExtension(Int32(6), collect(UInt8, 1:8))
    dir = mktempdir()
    for name in ("nifti2.nii", "nifti2.nii.gz")
        path = joinpath(dir, name)
        niwrite(path, NIVolume(raw, [ext]; nifti2=true, voxel_size=(2, 2, 3), orientation=affine))
        vol = niread(path)
        @test vol.header isa NIfTI.NIfTI2Header
        @test vol.header.vox_offset == 544 + 16
        @test vol.extensions[1].edata == ext.edata
        @test vol.raw == raw
        @test voxel_size(vol.header) == (2, 2, 3)
        @test getaffine(vol)[1:3, :] == affine
        @test NIfTI.get_qform(vol) ≈ NIfTI.get_sform(vol) atol = 1e-5
    end
    @test filesize(joinpath(dir, "nifti2.nii")) == 544 + 16 + sizeof(raw)
    # micron units (xyzt_units 3) at the Float64 precision of NIfTI-2
    micron = NIVolume(zeros(Float32, 2, 2, 2); nifti2=true, voxel_size=(1000.0, 500.0, 250.0), xyzt_units=3)
    @test voxel_size(micron.header) === (1.0, 0.5, 0.25)
    # a dimension beyond the Int16 range of NIfTI-1
    long = zeros(UInt8, 40_000)
    @test_throws InexactError NIVolume(long)
    niwrite(joinpath(dir, "long.nii"), NIVolume(long; nifti2=true))
    @test size(niread(joinpath(dir, "long.nii"))) == (40_000,)
end

@testset "qform matches sform" begin
    # rotation about the x axis by 30 degrees, then about z by 50 degrees
    rotx(t) = [1 0 0; 0 cos(t) -sin(t); 0 sin(t) cos(t)]
    rotz(t) = [cos(t) -sin(t) 0; sin(t) cos(t) 0; 0 0 1]
    rot = rotz(deg2rad(50)) * rotx(deg2rad(30))
    zooms = [2.0, 3.0, 4.5]
    for flip in (1, -1)
        # flip = -1 gives a negative determinant
        affine = [rot .* (zooms .* [1, 1, flip])' [10.0, -20.0, 30.5]; 0 0 0 1]
        @test sign(NIfTI._det3(affine)) == flip

        hdr = NIVolume(zeros(Float32, 2, 2, 2)).header
        setaffine(hdr, affine)
        @test hdr.qform_code == 1
        @test hdr.pixdim[1] == flip
        @test collect(hdr.pixdim[2:4]) ≈ zooms
        @test NIfTI.get_qform(hdr) ≈ NIfTI.get_sform(hdr) atol = 1e-5
        @test NIfTI.get_sform(hdr) ≈ affine atol = 1e-5

        vol = NIVolume(zeros(Float32, 2, 2, 2); orientation=Float32.(affine[1:3, :]))
        @test vol.header.qform_code == 1
        @test vol.header.pixdim[1] == flip
        @test collect(vol.header.pixdim[2:4]) ≈ zooms
        @test NIfTI.get_qform(vol) ≈ NIfTI.get_sform(vol) atol = 1e-5
    end

    # turns of 180 and ±160 degrees about each axis take every branch of the quaternion
    for axis in 1:3, t in deg2rad.((180, 160, -160))
        i, j = mod1(axis + 1, 3), mod1(axis + 2, 3)
        rot = [k == l ? 1.0 : 0.0 for k in 1:3, l in 1:3]
        rot[i, i] = rot[j, j] = cos(t)
        rot[j, i], rot[i, j] = sin(t), -sin(t)
        affine = [rot [5.0, 6, 7]; 0 0 0 1]
        hdr = NIVolume(zeros(Float32, 2, 2, 2)).header
        setaffine(hdr, affine)
        @test NIfTI.get_qform(hdr) ≈ affine atol = 1e-5
    end

    # an empty column becomes a unit axis
    @test NIfTI.mat44_to_quatern([1.0 0 0 0; 0 0 0 0; 0 0 1 0]) == (0, 0, 0, 0, 0, 0, 1, 1, 1, 1)

    # shear is dropped: the quaternion is that of the nearest rotation
    n = sqrt(1.01)
    b, c, d, _, _, _, dx, dy, dz, qfac = NIfTI.mat44_to_quatern([1.0 0.1 0 0; 0 1 0 0; 0 0 1 0])
    @test (dx, dy, dz, qfac) == (1, n, 1, 1)
    @test (b, c) == (0, 0)
    @test d ≈ sin(atan(-0.1 / n, 1 + 1 / n) / 2)

    # explicit voxel sizes win; without orientation they stay 1
    vol = NIVolume(zeros(Float32, 2, 2, 2); voxel_size=(1.0f0, 2.0f0, 3.0f0), orientation=Float32[0 -2.5 0 5; 2 0 0 6; 0 0 3 7])
    @test vol.header.pixdim[2:4] == (1, 2, 3)
    @test NIVolume(zeros(Float32, 2, 2, 2); orientation=Float32[0 -2.5 0 5; 2 0 0 6; 0 0 3 7]).header.pixdim[2:4] == (2, 2.5, 3)
    @test NIVolume(zeros(Float32, 2, 2, 2)).header.pixdim[2:4] == (1, 1, 1)

    # Method 2 and Method 3 together: the qform keeps its parameters, the sform takes the matrix
    A = Float32[0 -2.5 0 5; 2 0 0 6; 0 0 3 7]
    vol = NIVolume(zeros(Float32, 2, 2, 2); quatern_d=1, qoffset_x=1, qoffset_y=2, qoffset_z=3, orientation=A)
    h = vol.header
    @test (h.qform_code, h.sform_code) == (1, 1)
    @test (h.quatern_b, h.quatern_c, h.quatern_d) == (0, 0, 1)
    @test (h.qoffset_x, h.qoffset_y, h.qoffset_z) == (1, 2, 3)
    @test h.pixdim[1:4] == (1, 2, 2.5, 3)
    @test NIVolume(zeros(Float32, 2, 2, 2); qfac=-1.0f0, quatern_d=1, orientation=A).header.pixdim[1] == -1
    @test NIfTI.get_qform(h) ≈ [-2 0 0 1; 0 -2.5 0 2; 0 0 3 3; 0 0 0 1]
    @test NIfTI.get_sform(h)[1:3, :] == A
    path = joinpath(mktempdir(), "both.nii")
    niwrite(path, vol)
    h2 = niread(path).header
    @test (h2.quatern_d, h2.qoffset_x, h2.srow_x) == (h.quatern_d, h.qoffset_x, h.srow_x)

    # Method 2 alone with qfac unset writes qfac 1; files with the old qfac 0 give the same qform
    vol = NIVolume(zeros(Float32, 2, 2, 2); quatern_d=1, qoffset_x=1)
    @test (vol.header.qform_code, vol.header.pixdim[1]) == (1, 1)
    path = joinpath(mktempdir(), "method2.nii")
    niwrite(path, vol)
    @test niread(path).header.pixdim[1] == 1
    old = deepcopy(vol.header)
    old.pixdim = (0.0f0, old.pixdim[2:end]...)
    @test NIfTI.get_qform(old) == NIfTI.get_qform(vol.header)
    @test NIVolume(zeros(Float32, 2, 2, 2)).header.pixdim[1] == 0
end

@testset "polar decomposition of nearly singular matrices" begin
    # the second column is almost parallel to the first; the nearest rotation is
    # a quarter turn about z in the plane of the two columns
    for eps in (1e-35, 1e-155)
        b, c, d, _, _, _, _, _, _, qfac = NIfTI.mat44_to_quatern([1.0 1 0 0; 0 eps 0 0; 0 0 1 0])
        @test all(isfinite, (b, c, d))
        @test d ≈ -sin(pi / 8) atol = 1e-5
        @test (b, c, qfac) == (0, 0, 1)
    end
    # a singular matrix is perturbed to a rotation
    @test all(isfinite, NIfTI.mat44_to_quatern([1.0 1 0 0; 0 0 0 0; 0 0 1 0]))
end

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
    for T in (UInt8, Int8, Int16, UInt16, Int32, UInt32, Int64, UInt64, Float32, Float64,
              ComplexF32, ComplexF64, Bool),
        sz in ((5,), (2, 3, 4), (2, 3, 4, 2)), nifti2 in (false, true), gz in (false, true)
        vol = NIVolume(rand(T, sz...); nifti2=nifti2)
        @test spec_violations(vol, gz) == String[]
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
