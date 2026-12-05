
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

@testset "header extensions on write" begin
    dir = mktempdir()
    ecodes = Int32[44, 6]
    for nifti2 in (false, true), lens in ((5,), (5, 72))
        hdrsize = nifti2 ? 540 : 348
        data = rand(ComplexF32, 2, 2, 1, 8)
        payloads = [rand(UInt8, n) for n in lens]
        exts = [NIfTI.NIfTIExtension(ecodes[i], p) for (i, p) in enumerate(payloads)]
        sizes = [cld(8 + length(p), 16) * 16 for p in payloads]
        path = joinpath(dir, "ext_$(nifti2)_$(length(lens)).nii")
        niwrite(path, NIVolume(data, exts; nifti2=nifti2))

        bytes = read(path)
        vox_offset = hdrsize + 4 + sum(sizes)
        @test bytes[hdrsize+1:hdrsize+4] == [1, 0, 0, 0]
        @test length(bytes) == vox_offset + sizeof(data)

        back = niread(path)
        @test back.header isa (nifti2 ? NIfTI.NIfTI2Header : NIfTI.NIfTI1Header)
        @test back.header.vox_offset == vox_offset
        @test back.raw == data
        @test [e.ecode for e in back.extensions] == ecodes[1:length(lens)]
        for (i, p) in enumerate(payloads)
            edata = back.extensions[i].edata
            @test length(edata) == sizes[i] - 8
            @test edata[1:length(p)] == p
            @test all(iszero, edata[length(p)+1:end])
        end
    end

    # no extensions: an all-zero extender
    for (nifti2, hdrsize) in ((false, 348), (true, 540))
        path = joinpath(dir, "no_ext_$nifti2.nii")
        niwrite(path, NIVolume(rand(Float32, 2, 2, 2); nifti2=nifti2))
        @test read(path)[hdrsize+1:hdrsize+4] == [0, 0, 0, 0]
        @test isempty(niread(path).extensions)
    end

    # already aligned data is written unchanged
    io = IOBuffer()
    write(io, [NIfTI.NIfTIExtension(Int32(6), collect(UInt8, 1:8))])
    @test take!(io) == UInt8[1, 0, 0, 0, 16, 0, 0, 0, 6, 0, 0, 0, 1, 2, 3, 4, 5, 6, 7, 8]
end

@testset "extension codes" begin
    @test NIfTI.ecode(NIfTI.NIfTIExtension(Int32(44), UInt8[])) === :MRS
    @test NIfTI.ecode_to_int(:MRS) === Int32(44)
    @test NIfTI.ecode(NIfTI.NIfTIExtension(Int32(40), UInt8[])) === :Matlab
end

@testset "qform matches sform" begin
    # rotation about the x axis by 30 degrees, then about z by 50 degrees
    rotx(t) = [1 0 0; 0 cos(t) -sin(t); 0 sin(t) cos(t)]
    rotz(t) = [cos(t) -sin(t) 0; sin(t) cos(t) 0; 0 0 1]
    rot = rotz(deg2rad(50)) * rotx(deg2rad(30))
    zooms = [2.0, 3.0, 4.5]
    shift = [10.0, -20.0, 30.5]
    for flip in (1, -1)
        # flip = -1 gives a negative determinant
        affine = [rot .* (zooms .* [1, 1, flip])' shift; 0 0 0 1]
        @test sign(NIfTI._det3(affine)) == flip

        hdr = NIVolume(zeros(Float32, 2, 2, 2)).header
        setaffine(hdr, affine)
        @test hdr.qform_code == 1
        @test hdr.pixdim[1] == flip
        @test collect(hdr.pixdim[2:4]) ≈ zooms
        @test NIfTI.get_qform(hdr) ≈ NIfTI.get_sform(hdr) atol = 1e-5
        @test NIfTI.get_sform(hdr) ≈ affine atol = 1e-5

        vol = NIVolume(zeros(Float32, 2, 2, 2); voxel_size=(2.0f0, 3.0f0, 4.5f0),
            orientation=Float32.(affine[1:3, :]))
        @test vol.header.qform_code == 1
        @test vol.header.pixdim[1] == flip
        @test collect(vol.header.pixdim[2:4]) ≈ zooms
        @test NIfTI.get_qform(vol) ≈ NIfTI.get_sform(vol) atol = 1e-5
    end

    # a rotation by 180 degrees takes the second branch of the quaternion
    affine = [-1.0 0 0 5; 0 -1 0 6; 0 0 1 7; 0 0 0 1]
    hdr = NIVolume(zeros(Float32, 2, 2, 2)).header
    setaffine(hdr, affine)
    @test NIfTI.get_qform(hdr) ≈ affine atol = 1e-5

    # shear is dropped: the quaternion is that of the nearest rotation
    n = sqrt(1.01)
    b, c, d, _, _, _, dx, dy, dz, qfac = NIfTI.mat44_to_quatern([1.0 0.1 0 0; 0 1 0 0; 0 0 1 0])
    @test (dx, dy, dz, qfac) == (1, n, 1, 1)
    @test (b, c) == (0, 0)
    @test d ≈ sin(atan(-0.1 / n, 1 + 1 / n) / 2)

    @test_throws ErrorException NIVolume(zeros(2, 2); orientation=Float32[1 0 0 0; 0 1 0 0; 0 0 1 0], quatern_b=0.5f0)
end

@testset "NIfTI-2 output" begin
    dir = mktempdir()
    data = rand(Float32, 4, 3, 2)
    vol = NIVolume(data; nifti2=true, voxel_size=(2.0f0, 2.5f0, 3.0f0), time_step=1.5f0,
        descrip="described", orientation=Float32[0 -2.5 0 5; 2 0 0 6; 0 0 3 7])
    @test vol.header isa NIfTI.NIfTI2Header
    @test vol.header.sizeof_hdr == 540
    @test vol.header.magic == NIfTI.NP2_MAGIC
    @test vol.header.dim == (3, 4, 3, 2, 0, 0, 0, 0)
    @test voxel_size(vol.header) == (2.0, 2.5, 3.0)
    path = joinpath(dir, "out.nii.gz")
    niwrite(path, vol)
    back = niread(path)
    @test back.header isa NIfTI.NIfTI2Header
    @test back.raw == data
    @test voxel_size(back.header) == (2.0, 2.5, 3.0)
    @test time_step(back.header) == 1.5
    @test getaffine(back) == getaffine(vol)
    @test NIfTI.get_qform(back) ≈ NIfTI.get_sform(back) atol = 1e-5

    # a NIfTI-2 file written back stays NIfTI-2 and is unchanged
    original = joinpath(dirname(@__FILE__), "data/example_nifti2.nii.gz")
    path = joinpath(dir, "example_nifti2.nii")
    niwrite(path, niread(original))
    # the unused dims 6 to 8 (bytes 57, 65, 73) are 1 in the file and 0 when written
    expected = read(GzipDecompressorStream(open(original)))
    expected[[57, 65, 73]] .= 0
    @test read(path) == expected
    @test niread(path).header isa NIfTI.NIfTI2Header

    # setaffine on a NIfTI-2 header
    hdr = NIVolume(data; nifti2=true).header
    affine = [0 -2.5 0 5; 2 0 0 6; 0 0 -3 7; 0 0 0 1]
    setaffine(hdr, affine)
    @test NIfTI.get_qform(hdr) ≈ NIfTI.get_sform(hdr) atol = 1e-5
end

@testset "NIfTI-2 header built directly" begin
    dir = mktempdir()
    # dimensions beyond Int16 and Float64 values are kept
    data = zeros(Float32, 1, 1, 1, 40000)
    vol = NIVolume(data; nifti2=true, time_step=0.0003, voxel_size=(1.2, 1.2, 1.2),
        scl_slope=0.1, toffset=0.3, slice_duration=0.7, cal_max=1.1, intent_p1=0.9)
    @test vol.header.vox_offset == 544
    path = joinpath(dir, "long.nii")
    niwrite(path, vol)
    back = niread(path)
    @test back.header isa NIfTI.NIfTI2Header
    @test size(back) == (1, 1, 1, 40000)
    @test back.header.pixdim[2:5] == (1.2, 1.2, 1.2, 0.0003)
    @test (back.header.scl_slope, back.header.toffset, back.header.slice_duration) == (0.1, 0.3, 0.7)
    @test (back.header.cal_max, back.header.intent_p1) == (1.1, 0.9)
    @test voxel_size(back.header) == (1.2, 1.2, 1.2)
    @test_throws InexactError NIVolume(data)
end

@testset "NIfTI-2 conversion of a NIfTI-1 header" begin
    data = rand(Float32, 2, 2, 2)
    @test NIfTI.NIfTI2Header(NIVolume(data).header).vox_offset == 544
    exts = [NIfTI.NIfTIExtension(Int32(6), zeros(UInt8, 8))]
    @test NIfTI.NIfTI2Header(NIfTI.niupdate(NIVolume(data, exts)).header).vox_offset == 540 + 4 + 16
end

@testset "orientation without voxel_size" begin
    affine = Float32[0 -2.5 0 5; 2 0 0 6; 0 0 3 7]
    vol = NIVolume(zeros(Float32, 2, 2, 2); orientation=affine)
    @test collect(vol.header.pixdim[2:4]) ≈ [2, 2.5, 3]
    @test NIfTI.get_qform(vol) ≈ NIfTI.get_sform(vol) atol = 1e-5
    @test NIVolume(zeros(Float32, 2, 2, 2)).header.pixdim[2:4] == (1, 1, 1)
end

@testset "setaffine on a NIfTI-2 header" begin
    hdr = NIVolume(zeros(Float32, 2, 2, 2); nifti2=true).header
    setaffine(hdr, [0.1 0.2 0.3 0.4; 0.5 0.6 0.7 0.8; 0.9 1.1 1.2 1.3; 0 0 0 1])
    @test hdr.srow_x == (0.1, 0.2, 0.3, 0.4)
    @test hdr.srow_y == (0.5, 0.6, 0.7, 0.8)
    @test hdr.srow_z == (0.9, 1.1, 1.2, 1.3)
    @test hdr.qoffset_z == 1.3
end

@testset "polar decomposition of nearly singular matrices" begin
    # the second column is almost parallel to the first; the nearest rotation is
    # a quarter turn about z in the plane of the two columns
    for eps in (1e-35, 1e-155)
        b, c, d, _, _, _, _, _, _, qfac = NIfTI.mat44_to_quatern([1.0 1 0 0; 0 eps 0 0; 0 0 1 0])
        @test all(isfinite, (b, c, d))
        @test b^2 + c^2 + d^2 ≈ 1 - cos(pi / 8)^2 atol = 1e-5
        @test d ≈ -sin(pi / 8) atol = 1e-5
        @test (b, c, qfac) == (0, 0, 1)
    end
    # a singular matrix is perturbed to a rotation
    q = NIfTI.mat44_to_quatern([1.0 1 0 0; 0 0 0 0; 0 0 1 0])
    @test all(isfinite, q)
end

@testset "extension write returns the byte count" begin
    exts = [NIfTI.NIfTIExtension(Int32(44), rand(UInt8, 5)), NIfTI.NIfTIExtension(Int32(6), rand(UInt8, 72))]
    @test write(IOBuffer(), exts) == 4 + 16 + 80
    @test write(IOBuffer(), NIfTI.NIfTIExtension[]) == 4
end
