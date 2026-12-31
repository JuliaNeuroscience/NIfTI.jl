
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

@testset "voxel_size converts to mm" begin
    # spatial codes of xyzt_units: 0 unknown, 1 meter, 2 mm, 3 micron, 5 undefined; 16 is msec
    for (code, mm) in (0 => 2, 1 => 2000, 2 => 2, 3 => 0.002, 5 => 2), nifti2 in (false, true)
        vol = NIVolume(zeros(Float32, 2, 2, 2); voxel_size=(2, 2, 2), xyzt_units=code + 16, nifti2=nifti2)
        @test all(voxel_size(vol.header) .≈ mm)
    end
end

@testset "time_step converts to ms" begin
    # temporal codes of xyzt_units: 0 unknown, 8 sec, 16 msec, 24 usec, 32 Hz, 56 undefined; 2 is mm
    for (code, ms) in (0 => 3, 8 => 3000, 16 => 3, 24 => 0.003, 32 => 3, 56 => 3), nifti2 in (false, true)
        vol = NIVolume(zeros(Float32, 2, 2, 2, 2); time_step=3, xyzt_units=code + 2, nifti2=nifti2)
        @test time_step(vol.header) ≈ ms
    end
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

# Write a volume read from dual file storage to a single file
for ext in (".nii", ".nii.gz")
    path = joinpath(TEMP_DIR_NAME, tempname() * ext)
    img = niread(HDR)
    @test img.header.magic == NIfTI.NI1_MAGIC
    niwrite(path, img)
    @test niread(path).raw == img.raw
end
let vol = NIVolume(ones(Float32, 2, 2); nifti2=true), path = joinpath(TEMP_DIR_NAME, "$(tempname()).nii")
    vol.header.magic = NIfTI.NI2_MAGIC
    niwrite(path, vol)
    @test niread(path).raw == ones(2, 2)
end

@testset "masks" begin
    path = joinpath(mktempdir(), "mask.nii")
    data = rand(Bool, 3, 5, 7)
    for mask in (data, BitArray(data), view(data, :, :, :))
        # UInt8 by default
        vol = NIVolume(mask)
        @test (vol.header.datatype, vol.header.bitpix) == (2, 8)
        niwrite(path, vol)
        @test read(path)[353:end] == vec(data)

        # one bit per voxel on request, and again when the volume read is written
        vol.header.datatype = 1
        niwrite(path, vol)
        bytes = read(path)
        vol = niread(path)
        @test vol.raw isa BitArray{3} && vol.raw == data && vol.header.bitpix == 1
        niwrite(path, vol)
        @test read(path) == bytes

        # only a Bool volume can have it
        niwrite(path, NIVolume(vol.header, Float32.(data)))
        @test niread(path).raw isa Array{Float32,3}
    end
end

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

@testset "typed read" begin
    path(ext=".nii") = joinpath(TEMP_DIR_NAME, tempname() * ext)

    # same data and header as niread(file), for every datatype
    for S in (Bool, UInt8, Int8, Int16, UInt16, Int32, UInt32, Int64, UInt64, Float32, Float64, ComplexF32, ComplexF64),
        nifti2 in (false, true), ext in (".nii", ".nii.gz")

        raw = S <: Integer ? rand(S, 3, 5, 7) : rand(S, 3, 5, 7) .* 100
        file = path(ext)
        niwrite(file, NIVolume(raw, [NIfTI.NIfTIExtension(6, UInt8[1, 2, 3])]; scl_slope=2, scl_inter=1, nifti2=nifti2))
        ref = niread(file)
        for T in (S <: Complex ? (ComplexF32,) : S === Int16 ? (Float32, Float64, ComplexF32) : (Float32,))
            vol = @inferred niread(file, NIVolume{T,3})
            @test vol isa NIVolume{T,3,Array{T,3}}
            @test vol.raw == T.(raw)
            @test vol[2, 3, 4] ≈ 2 * T(raw[2, 3, 4]) + 1
            @test vol.header.scl_slope == ref.header.scl_slope && vol.header.pixdim == ref.header.pixdim
            @test vol.header.datatype == NIfTI.eltype_to_int16(T)
            @test only(vol.extensions).edata == only(ref.extensions).edata
        end
        S <: Complex && @test_throws ArgumentError niread(file, NIVolume{Float32,3})
    end

    # DT_BINARY without padding: 105 bits in 14 bytes, also if the unused bits are set
    raw = rand(Bool, 3, 5, 7)
    vol = NIVolume(raw)
    vol.header.datatype = 1
    bytes = codeunits(sprint(write, vol))[1:352+14]
    file = path()
    for last in (bytes[end], bytes[end] | 0xfe)
        bytes[end] = last
        write(file, bytes)
        open(io -> write(io, bytes), GzipCompressorStream, file * ".gz", "w")
        for f in (file, file * ".gz")
            @test niread(f, NIVolume{Float32,3}).raw == raw
            @test niread(f).raw == BitArray(raw)
            @test niread(f).raw isa BitArray
        end
    end

    # a mask with axes that do not start at 1, as UInt8 and with one bit per voxel
    rows = Base.IdentityUnitRange(2:3)
    for mask in (view(rand(Bool, 4), rows), view(rand(Bool, 4, 4), rows, :)), datatype in (2, 1)
        vol = NIVolume(mask)
        vol.header.datatype = datatype
        niwrite(file, vol)
        @test niread(file).raw == collect(mask)
    end

    # reference files: dual storage and big endian
    for file in (NII, HDR, GZIPPED_HDR)
        @test niread(file, NIVolume{Float32,4}).raw == niread(file).raw
    end
    be = joinpath(dirname(@__FILE__), "data/avg152T1_LR_nifti.nii.gz")
    @test niread(be, NIVolume{Float32,3}).raw == niread(be).raw
    for S in (Int16, Float32, ComplexF64)
        raw = rand(S, 3, 4)
        file = path()
        open(file, "w") do io
            write(io, NIfTI.byteswap(NIfTI.niupdate(NIVolume(raw)).header), zeros(UInt8, 4), hton.(raw))
        end
        T = S <: Complex ? ComplexF64 : Float32
        @test niread(file, NIVolume{T,2}).raw == niread(file).raw == raw
        @test_throws ArgumentError niread(file, NIVolume{T,2}; mmap=true)
    end

    # blocks of the conversion
    raw = rand(Int16, 300, 300)
    file = path()
    niwrite(file, NIVolume(raw))
    @test niread(file, NIVolume{Float32,2}).raw == raw

    # number of dimensions
    @test size(niread(file, NIVolume{Float32,5})) == (300, 300, 1, 1, 1)
    @test_throws DimensionMismatch niread(file, NIVolume{Float32,1})
    niwrite(file, NIVolume(ones(Float32, 2, 1, 3, 1, 1)))
    @test size(niread(file, NIVolume{Float32,3})) == (2, 1, 3)
    @test_throws DimensionMismatch niread(file, NIVolume{Float32,2})
    vol = niread(file, NIVolume{Float32,3})
    niwrite(file, vol)
    @test size(niread(file)) == (2, 1, 3)

    # memory mapping
    @test niread(file, NIVolume{Float32,3}; mmap=true).raw == ones(2, 1, 3)
    @test_throws ArgumentError niread(file, NIVolume{Float64,3}; mmap=true)
    gz = path(".nii.gz")
    niwrite(gz, NIVolume(ones(Float32, 2, 2)))
    @test_throws ErrorException niread(gz, NIVolume{Float32,2}; mmap=true)

    for V in (NIVolume{Int16,3}, NIVolume{Union{Float32,Float64},3}, NIVolume{Float32,8})
        @test_throws ArgumentError niread(file, V)
    end

    # the file is closed after reading, and a mapped volume stays valid
    for ext in (".nii", ".nii.gz")
        file = path(ext)
        niwrite(file, NIVolume(ones(Float32, 2, 2)))
        @test niread(file).raw == niread(file, NIVolume{Float32,2}).raw == ones(2, 2)
        rm(file)
        @test !isfile(file)
    end
    file = path()
    niwrite(file, NIVolume(ones(Float32, 2, 2)))
    vol = niread(file; mmap=true, mode="r+")
    vol.raw[2, 1] = 5
    NIfTI.Mmap.sync!(vol.raw)
    @test niread(file).raw == Float32[1 1; 5 1]

    # the file is closed after an error: empty, no NIfTI file, no data, no .img file
    no_data = codeunits(sprint(write, NIVolume(ones(Float32, 2, 2))))[1:end-1]
    for (content, ext) in (UInt8[] => ".nii", zeros(UInt8, 400) => ".nii", no_data => ".nii", read(HDR) => ".hdr")
        file = path(ext)
        write(file, content)
        @test_throws Exception niread(file, NIVolume{Float32,4})
        @test_throws Exception niread(file)
        rm(file)
        @test !isfile(file)
    end
end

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
    for f in (v -> v[1, 1] = 1, v -> v[1] = 1, v -> v[CartesianIndex(1, 1)] = 1,
              v -> v[:, 1] .= 1, v -> v .= 1, v -> fill!(v, 1))
        @test_throws "read-only" f(vol)
    end
    @test vol.raw == Int16[1 2; 3 4]
end

# As another package could define it for its own use
Base.setindex!(vol::NIVolume{Float64,1}, v, i...) = setindex!(vol.raw, v, i...)
@testset "a more specific setindex! of another package is not ambiguous" begin
    vol = NIVolume(zeros(3))
    vol[1] = 1
    vol[2:3] .= 2
    @test vol.raw == [1, 2, 2]
end

@testset "indexing returns the element type of the volume" begin
    for raw in (Int16[1 2; 3 4], Float32[1 2; 3 4], Float64[1 2; 3 4], ComplexF32[1 2; 3 4], [true false; true true]),
        slope in (0, 1), nifti2 in (false, true)

        vol = NIVolume(raw; scl_slope=slope, nifti2=nifti2)
        @test @inferred(vol[1, 2]) isa eltype(vol)
        @test vol[1, 2] == raw[1, 2]
        @test Array(vol) == raw
    end
    @test NIVolume(Int16[1 2; 3 4]; scl_slope=0.5, scl_inter=1, nifti2=true)[2, 2] === 3.0f0
end

@testset "sum of a volume keeps the precision of Float32" begin
    raw = Int16.(mod.(reshape(1:200^3, 200, 200, 200), 2001))
    @test sum(NIVolume(raw)) ≈ sum(Int64, raw) rtol = 1e-6
    @test sum(NIVolume(raw; scl_slope=0.5, scl_inter=3)) ≈ sum(Int64, raw) / 2 + 3 * length(raw) rtol = 1e-6
    @test IndexStyle(NIVolume(raw)) == IndexLinear()

    # a raw array without linear indexing
    vol = NIVolume(view(raw, 1:2, 1:3, 1:4); scl_slope=2)
    @test IndexStyle(vol) == IndexCartesian()
    @test Array(vol) == 2 .* raw[1:2, 1:3, 1:4] && vol[end] == vol[2, 3, 4]
end

@testset "bitpix matches datatype on write" begin
    # bitpix is the number of bits per voxel as stored, so it has to agree with
    # datatype, for every type NIfTI.jl can write.
    dir = mktempdir()
    expected = Dict(Bool => 8, UInt8 => 8, Int8 => 8, Int16 => 16, UInt16 => 16,
                    Int32 => 32, UInt32 => 32, Int64 => 64, UInt64 => 64,
                    Float32 => 32, Float64 => 64, ComplexF32 => 64, ComplexF64 => 128)
    for (T, bits) in expected
        img = T <: Complex ? rand(T, 4, 4, 2) :
              T === Bool ? rand(Bool, 4, 4, 2) : T.(rand(0:5, 4, 4, 2))
        path = joinpath(dir, "bitpix_$T.nii")
        niwrite(path, NIVolume(img))
        vol = niread(path)
        @test vol.header.bitpix == bits
        @test eltype(vol.raw) === (T === Bool ? UInt8 : T)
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

@testset "read only the header" begin
    fields(h) = [getfield(h, i) for i in 1:nfields(h)]
    big_endian = joinpath(dirname(@__FILE__), "data/avg152T1_LR_nifti.nii.gz")
    nifti2 = joinpath(dirname(@__FILE__), "data/example_nifti2.nii.gz")
    for file in (NII, GZIPPED_NII, HDR, GZIPPED_HDR, big_endian, nifti2)
        header = niread(file, NIfTI.NIfTIHeader)
        @test typeof(header) == typeof(niread(file).header)
        @test fields(header) == fields(niread(file).header)
    end

    # the volume is not read, and the file is closed
    file = tempname() * ".nii"
    write(file, read(NII)[1:348])
    @test niread(file, NIfTI.NIfTIHeader).dim == niread(NII).header.dim
    write(file, zeros(UInt8, 400))
    @test_throws ErrorException niread(file, NIfTI.NIfTIHeader)
    rm(file)
end

@testset "niwrite after an error" begin
    for ext in (".nii", ".nii.gz")
        path = tempname() * ext
        good = NIVolume(rand(Float32, 2, 3, 4))
        niwrite(path, good)
        bytes = read(path)
        # an element type, a size and a number of dimensions that the header cannot store
        for raw in (zeros(Float16, 2, 2), zeros(UInt8, 40_000), zeros(Float32, ntuple(_ -> 1, 8)))
            @test_throws Exception niwrite(path, NIVolume(deepcopy(good.header), raw))
            @test read(path) == bytes
        end

        # the file is closed when writing the volume fails; Windows cannot delete an open file
        failing = NIfTI.mappedarray(x -> x < 5 ? x : error("no data"), Float32.(1:10))
        @test_throws ErrorException niwrite(path, NIVolume(failing))
        rm(path)
    end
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

@testset "a NIVolume as raw data" begin
    inner = NIVolume(reshape(Int16.(1:24), 2, 3, 4); scl_slope=2, scl_inter=1)
    path = tempname() * ".nii"
    for vol in (NIVolume(inner; scl_slope=3), NIVolume(deepcopy(inner.header), inner))
        niwrite(path, vol)
        @test filesize(path) == 352 + 24 * sizeof(Float32)
        @test niread(path).raw == inner
        @test niread(path) == vol
    end
end

@testset "volume on the grid of another volume" begin
    ext = NIfTI.NIfTIExtension(Int32(6), collect(UInt8, 1:8))
    raw = reshape(Int16.(1:48), 2, 3, 4, 2)
    for nifti2 in (false, true)
        path = joinpath(mktempdir(), "vol.nii")
        niwrite(path, NIVolume(raw, [ext]; nifti2=nifti2, scl_slope=2, scl_inter=1, cal_max=97, time_step=1.5,
            orientation=Float32[0 0 2 -2; -3 0 0 3; 0 -4 0 4], descrip="text"))
        vol = niread(path)
        before = sprint(write, vol)

        # the values are not scaled again
        for data in (Float32.(vol), vol[:, :, :, 1], vol .> 50, ComplexF32.(vol), vol)
            new = NIVolume(data, vol)
            @test new == data && size(new) == size(data)
            niwrite(path, new)
            new = niread(path)
            @test new == data
            @test typeof(new.header) === typeof(vol.header)
            @test getaffine(new) == getaffine(vol) && voxel_size(new.header) == voxel_size(vol.header)
            @test new.header.descrip == vol.header.descrip && time_step(new.header) == time_step(vol.header)
            @test new.header.cal_max == 0 && new.extensions[1].edata == ext.edata
        end

        # the volumes share no header or extensions
        new = NIVolume(zeros(2, 3, 4), vol)
        new.header.qoffset_x = 7
        new.extensions[1].edata[1] = 0xff
        empty!(new.extensions)
        @test sprint(write, vol) == before
        @test_throws ArgumentError NIVolume(zeros(ntuple(_ -> 1, 8)), vol)
    end
end

@testset "extensions in both byte orders, with padding" begin
    data = rand(Int16, 2, 3, 4)
    exts = [NIfTI.NIfTIExtension(Int32(44), rand(UInt8, 24)), NIfTI.NIfTIExtension(Int32(6), rand(UInt8, 8))]
    for nifti2 in (false, true), swapped in (false, true), padding in (0, 8, 16)
        order = swapped ? bswap : identity
        hdr = NIfTI.niupdate(NIVolume(data, exts; nifti2=nifti2)).header
        hdr.vox_offset += padding
        bytes = sprint() do io
            write(io, swapped ? NIfTI.byteswap(hdr) : hdr, UInt8[1, 0, 0, 0])
            for ex in exts
                write(io, order(Int32(NIfTI.esize(ex))), order(ex.ecode), ex.edata)
            end
            write(io, zeros(UInt8, padding), order.(data))
        end
        path = tempname() * ".nii"
        write(path, bytes)
        open(io -> write(io, bytes), GzipCompressorStream, path * ".gz", "w")
        for vol in (niread(path), niread(path * ".gz"))
            @test vol.raw == data
            @test [ex.ecode for ex in vol.extensions] == [44, 6]
            @test [ex.edata for ex in vol.extensions] == [ex.edata for ex in exts]
        end
    end

    # sizes in the second of two extensions with 32 and 16 bytes, starting at byte 352
    vol = NIVolume(data, exts)
    bytes = Vector{UInt8}(codeunits(sprint(write, vol)))
    path = tempname() * ".nii"
    for esize in Int32[12, 8] # not a multiple of 16
        bytes[385:388] = reinterpret(UInt8, [esize])
        bytes[385+esize:400] .= 0
        write(path, bytes)
        @test niread(path).raw == data
        @test [length(ex.edata) for ex in niread(path).extensions] == [24, esize - 8]
    end
    for esize in Int32[-16, 4, 32] # impossible
        bytes[385:388] = reinterpret(UInt8, [esize])
        write(path, bytes)
        @test_throws ErrorException niread(path)
    end

    # NIfTI.jl 0.6.3 and older: no extender, and vox_offset is too small
    hdr = NIfTI.niupdate(vol).header
    for (esize, ecode) in ((32, 6), (32, 18), (40, 0), (256, 6))
        hdr.vox_offset = 348 + esize
        edata = [ones(UInt8, 10); zeros(UInt8, esize - 18)]
        write(path, sprint(write, hdr), Int32[esize, ecode], edata, zeros(UInt8, 8), data)
        @test_throws ErrorException niread(path)
    end
end

@testset "extensions of a .hdr/.img pair" begin
    data = rand(Int16, 2, 3, 4)
    exts = [NIfTI.NIfTIExtension(Int32(44), rand(UInt8, 24)), NIfTI.NIfTIExtension(Int32(6), rand(UInt8, 8))]
    stem = tempname()
    path = stem * ".hdr"
    for nifti2 in (false, true), swapped in (false, true), vox_offset in (0, 368)
        order = swapped ? bswap : identity
        hdr = NIfTI.niupdate(NIVolume(data; nifti2=nifti2)).header
        hdr.magic = nifti2 ? NIfTI.NI2_MAGIC : NIfTI.NI1_MAGIC
        hdr.vox_offset = vox_offset
        write(stem * ".img", zeros(UInt8, vox_offset), order.(data))
        header = sprint(write, swapped ? NIfTI.byteswap(hdr) : hdr)
        ext = [sprint(write, order(Int32(NIfTI.esize(ex))), order(ex.ecode), ex.edata) for ex in exts]
        extender = UInt8[1, 0, 0, 0]
        # what follows the header, and the number of extensions in it
        for (rest, n) in (((extender, ext...), 2), ((extender, ext[1], ext[2][1:12]), 1),
                          ((zeros(UInt8, 4), ext...), 0), ((UInt8[1, 0],), 0))
            write(path, header, rest...)
            open(io -> write(io, read(path)), GzipCompressorStream, path * ".gz", "w")
            niwrite(stem * ".nii", niread(path))
            for vol in (niread(path), niread(path * ".gz"), niread(stem * ".nii"))
                @test vol.raw == data
                @test [ex.ecode for ex in vol.extensions] == [44, 6][1:n]
                @test [ex.edata for ex in vol.extensions] == [ex.edata for ex in exts[1:n]]
            end
        end
    end

    # an ANALYZE header has no magic string, and what follows it is not an extension
    hdr = NIfTI.niupdate(NIVolume(data)).header
    hdr.magic = (0x00, 0x00, 0x00, 0x00)
    hdr.vox_offset = 0
    write(stem * ".img", data)
    write(path, sprint(write, hdr), sprint(write, exts))
    @test niread(path).raw == data
    @test isempty(niread(path).extensions)
end

@testset "the volume starts at vox_offset" begin
    data = rand(Float32, 2, 3, 4)
    for nifti2 in (false, true)
        stem = tempname()
        hdr = NIfTI.niupdate(NIVolume(data; nifti2=nifti2)).header
        hdr.vox_offset += 48
        # nonzero bytes between the extender and the volume
        bytes = sprint() do io
            write(io, hdr, zeros(UInt8, 4), fill(0x01, 48), data)
        end
        write(stem * ".nii", bytes)
        open(io -> write(io, bytes), GzipCompressorStream, stem * ".nii.gz", "w")

        # dual file storage: vox_offset counts from the start of the .img file
        hdr.magic = nifti2 ? NIfTI.NI2_MAGIC : NIfTI.NI1_MAGIC
        hdr.vox_offset = 32
        write(stem * ".hdr", sprint(write, hdr), zeros(UInt8, 4))
        write(stem * ".img", fill(0x01, 32), data)

        for ext in (".nii", ".nii.gz", ".hdr")
            @test niread(stem * ext).raw == data
            @test niread(stem * ext, NIVolume{Float32,3}).raw == data
        end
        @test niread(stem * ".nii"; mmap=true).raw == data
        @test niread(stem * ".hdr"; mmap=true).raw == data

        # a vox_offset below the minimum counts as the minimum
        for vox_offset in (nifti2 ? (0, -16) : (0, -16, NaN))
            hdr.vox_offset = vox_offset
            hdr.magic = nifti2 ? NIfTI.NI2_MAGIC : NIfTI.NI1_MAGIC
            low = tempname()
            write(low * ".hdr", sprint(write, hdr))
            write(low * ".img", data)
            @test niread(low * ".hdr").raw == data
            hdr.magic = nifti2 ? NIfTI.NP2_MAGIC : NIfTI.NP1_MAGIC
            write(low * ".nii", sprint(write, hdr), zeros(UInt8, 4), data)
            @test niread(low * ".nii").raw == data
        end
    end
end

@testset "NIfTI-1 header from another header" begin
    fields(h) = [f => getfield(h, f) for f in fieldnames(typeof(h))]
    raw = reshape(Int16.(1:24), 2, 3, 4)
    new(nifti2) = NIVolume(raw; nifti2=nifti2, voxel_size=(0.1, 2, 3), time_step=1.5, dim_info=(1, 2, 3),
        orientation=Float32[0 0 2 -2; -3 0 0 3; 0 -4 0 4], scl_slope=0.3, scl_inter=-1, intent_code=1005,
        intent_p1=0.7, intent_name="name", slice_code=3, slice_duration=0.2, toffset=4, cal_max=9,
        cal_min=-9, descrip="text", aux_file="aux", xyzt_units=10).header
    h1, h2 = new(false), new(true)
    before = fields(h2)
    @test fields(NIfTI.NIfTI1Header(h2)) == fields(h1)
    @test fields(h2) == before

    for h in (h1, h2)
        c = copy(h)
        @test typeof(c) === typeof(h) && fields(c) == fields(h)
        c.descrip = ntuple(_ -> 0x01, 80)
        @test h.descrip[1] == UInt8('t')
    end
    c = NIfTI.NIfTI1Header(h1)
    @test c !== h1 && fields(c) == fields(h1)

    # a NIfTI-2 file written as NIfTI-1
    ext = NIfTI.NIfTIExtension(Int32(6), collect(UInt8, 1:8))
    path = tempname() * ".nii"
    niwrite(path, NIVolume(h2, [ext], raw))
    vol = niread(path)
    niwrite(path, NIVolume(NIfTI.NIfTI1Header(vol.header), vol.extensions, vol.raw))
    vol1 = niread(path)
    @test vol1.header isa NIfTI.NIfTI1Header
    @test vol1.raw == raw && vol1 ≈ vol && getaffine(vol1) == getaffine(vol)
    @test vol1.extensions[1].edata == ext.edata

    # the limits of NIfTI-1
    for (field, good, bad) in ((:dim, (1, 32767, 1, 1, 1, 1, 1, 1), (1, 32768, 1, 1, 1, 1, 1, 1)),
                               (:intent_code, 32767, 40_000), (:slice_end, 32767, 32768), (:slice_code, 255, -1),
                               (:scl_slope, 1e-37, 1e-50), (:scl_slope, 0, 1e-40), (:scl_slope, -1e38, -1e50),
                               (:srow_x, (1, 1e-50, 0, 1e38), (1, 0, 0, 1e39)), (:cal_max, Inf, 1e39))
        h = copy(h2)
        setproperty!(h, field, good)
        @test getfield(NIfTI.NIfTI1Header(h), field) == Float32.(good)
        setproperty!(h, field, bad)
        @test_throws ArgumentError NIfTI.NIfTI1Header(h)
    end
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
    @test_throws "nifti2=true" NIVolume(long)
    @test_throws ArgumentError niwrite(joinpath(dir, "long.nii"), NIVolume(NIVolume([1]).header, long))
    @test NIVolume(long[1:32767]).header.dim[2] == 32767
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

    # Method 1: without a qform the matrix only has the voxel sizes
    vol = NIVolume(zeros(Float32, 2, 2, 2); voxel_size=(2, 3, 4))
    @test vol.header.qform_code == 0
    @test NIfTI.get_qform(vol) == [2 0 0 0; 0 3 0 0; 0 0 4 0; 0 0 0 1]
    @test NIVolume(zeros(Float32, 2, 2, 2)).header.pixdim[1] == 0
end

@testset "getaffine with a stated element type" begin
    x = 0.1234567890123
    for nifti2 in (false, true)
        S = nifti2 ? Float64 : Float32
        # rotation by 0.3 around z, voxel sizes 2, 3, 4
        vol = NIVolume(zeros(Float32, 2, 2, 2); voxel_size=(2, 3, 4), quatern_d=sin(0.15), qoffset_x=x, nifti2=nifti2)
        qform = [2cos(0.3) -3sin(0.3) 0 x; 2sin(0.3) 3cos(0.3) 0 0; 0 0 4 0; 0 0 0 1]
        A = @inferred getaffine(Float64, vol)
        @test A isa Matrix{Float64}
        @test isapprox(A, qform; rtol=4eps(S))
        @test getaffine(vol) isa Matrix{Float32} && getaffine(vol) ≈ qform

        # without a qform the affine is the voxel sizes
        vol.header.qform_code = 0
        @test getaffine(Float64, vol) == [2 0 0 0; 0 3 0 0; 0 0 4 0; 0 0 0 1]
        @test getaffine(vol) isa Matrix{Float32}

        vol.header.sform_code = 1
        vol.header.srow_x = (1, 0, 0, x)
        @test getaffine(Float64, vol)[1, 4] === Float64(S(x))
        @test getaffine(vol)[1, 4] === Float32(x)
    end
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

include("spec.jl")
