module NIfTI

using CodecZlib, Mmap, MappedArrays, TranscodingStreams

import Base.getindex, Base.size, Base.ndims, Base.length, Base.write, Base64
export NIVolume, niread, niwrite, voxel_size, time_step, vox, getaffine, setaffine

include("parsers.jl")
include("extensions.jl")
include("volume.jl")
include("headers.jl")

"""
    NIVolume{T<:Number,N,R} <: AbstractArray{T,N}
An `N`-dimensional NIfTI volume, with raw data of type 
`R`. Note that if `R <: Number`, it will be converted to `Float32`. Additionally, the header is automatically
updated to be consistent with the raw volume.
The constructor builds a NIfTI-1 header, or a NIfTI-2 header with `nifti2=true`, which is needed for
a dimension above 32767.

# Members
- `header`: a `NIfTIHeader`
- `extensions`: a Vector of `NIfTIExtension`s 
- `raw`: Raw data of type `R`
"""
struct NIVolume{T<:Number,N,R} <: AbstractArray{T,N}
    header::NIfTIHeader
    extensions::Vector{NIfTIExtension}
    raw::R
end
NIVolume(header::NIfTIHeader, extensions::Vector{NIfTIExtension}, raw::R) where {R} =
    niupdate(new(header, extensions, raw))

NIVolume(header::NIfTIHeader, extensions::Vector{NIfTIExtension}, raw::AbstractArray{T,N}) where {T<:Number,N} =
    NIVolume{typeof(one(T) * 1.0f0 + 1.0f0),N,typeof(raw)}(header, extensions, raw)
NIVolume(header::NIfTIHeader, raw::AbstractArray{T,N}) where {T<:Number,N} =
    NIVolume{typeof(one(T) * 1.0f0 + 1.0f0),N,typeof(raw)}(header, NIfTIExtension[], raw)

NIVolume(header::NIfTIHeader, extensions::Vector{NIfTIExtension}, raw::AbstractArray{Bool,N}) where {N} =
    NIVolume{Bool,N,typeof(raw)}(header, extensions, raw)
NIVolume(header::NIfTIHeader, raw::AbstractArray{Bool,N}) where {N} =
    NIVolume{Bool,N,typeof(raw)}(header, NIfTIExtension[], raw)

header(x::NIVolume) = getfield(x, :header)

include("coordinates.jl")

# Always in ms
"""
    time_step(header::NIfTIHeader)

Get the TR **in ms** from a `NIfTIHeader`. A value without a time unit is returned as stored.
"""
time_step(header::NIfTIHeader) =
    header.pixdim[5] * get(TIME_UNIT_MULTIPLIERS, (header.xyzt_units >> 3) & 0x07, 1.0)

# Gets the size of a type in bits
nibitpix(t::Type) = Int16(sizeof(t) * 8)
nibitpix(::Type{Bool}) = Int16(1)

# Constructor
function NIVolume(
    # Optional MRI volume; if not given, an empty volume is used
    raw::AbstractArray{T}=Int16[],
    extensions::Union{Vector{NIfTIExtension},Nothing}=nothing;

    # Fields specified as UNUSED in NIfTI1 spec
    data_type::AbstractString="", db_name::AbstractString="", extents::Integer=Int32(0),
    session_error::Integer=Int16(0), regular::Integer=Int8(0), glmax::Integer=Int32(0),
    glmin::Integer=Int16(0),

    # The frequency encoding, phase encoding and slice dimensions.
    dim_info::NTuple{3,Integer}=(0, 0, 0),
    # Describes data contained in the file; for valid values, see
    # http://nifti.nimh.nih.gov/nifti-1/documentation/nifti1fields/nifti1fields_pages/group__NIfTI1__INTENT__CODES.html
    intent_p1::Real=0.0f0, intent_p2::Real=0.0f0, intent_p3::Real=0.0f0,
    intent_code::Integer=Int16(0), intent_name::AbstractString="",
    # Information about which slices were acquired, in case the volume has been padded
    slice_start::Integer=Int16(0), slice_end::Integer=Int16(0), slice_code=UInt8(0),
    # The size of each voxel and the time step. These are formulated in mm unless xyzt_units is
    # explicitly specified (default: the column norms of `orientation` if given, else 1)
    voxel_size::Union{NTuple{3,Real},Nothing}=nothing, time_step::Real=0.0f0, xyzt_units=UInt8(18),
    # Slope and intercept by which volume shoudl be scaled
    scl_slope::Real=1.0f0, scl_inter::Real=0.0f0,
    # These describe how data should be scaled when displayed on the screen. They are probably
    # rarely used
    cal_max::Real=0.0f0, cal_min::Real=0.0f0,
    # The amount of time taken to acquire a slice
    slice_duration::Real=0.0f0,
    # Indicates a non-zero start point for time axis
    toffset::Real=0.0f0,

    # "Any text you like"
    descrip::AbstractString="",
    # Name of auxiliary file
    aux_file::AbstractString="",

    # Parameters for Method 2. See the NIfTI spec
    qfac::Float32=0.0f0, quatern_b::Real=0.0f0, quatern_c::Real=0.0f0, quatern_d::Real=0.0f0,
    qoffset_x::Real=0.0f0, qoffset_y::Real=0.0f0, qoffset_z::Real=0.0f0,
    # Orientation matrix for Method 3
    orientation::Union{Matrix{Float32},Nothing}=nothing,
    # Build a NIfTI-2 header instead of a NIfTI-1 header
    nifti2::Bool=false) where {T<:Number}
    local t
    if isempty(raw)
        raw = Int16[]
        t = Int16
    else
        t = T === Bool ? UInt8 : T
    end

    if extensions === nothing
        extensions = NIfTIExtension[]
    end

    method2 = qfac != 0 || quatern_b != 0 || quatern_c != 0 || quatern_d != 0 || qoffset_x != 0 ||
              qoffset_y != 0 || qoffset_z != 0
    method3 = orientation !== nothing

    # a new variable, not a reassignment of the keyword: a reassigned variable
    # captured by the closures below would be boxed and lose its type
    srow = orientation === nothing ? zeros(Float32, 3, 4) : orientation
    if size(srow) != (3, 4)
        error("Orientation matrix must be of dimensions (3, 4)")
    end

    if slice_start == 0 && slice_end == 0 && dim_info[3] != 0
        slice_start = 0
        slice_end = size(raw, dim_info[3]) - 1
    end

    # with an orientation matrix (method 3), the voxel sizes and, unless method 2 parameters
    # are given, the qform come from it; with a qform, an unset qfac becomes 1
    q3 = method3 ? mat44_to_quatern(srow) : (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, Float64(qfac))
    qf = qfac == 0 ? 1.0 : Float64(qfac)
    q = method2 ? Float64.((quatern_b, quatern_c, quatern_d, qoffset_x, qoffset_y, qoffset_z, q3[7], q3[8], q3[9], qf)) : q3
    voxsize = voxel_size === nothing ? (q[7], q[8], q[9]) : voxel_size

    nifti2 || check_nifti1_size(size(raw))
    dim = to_dim_i16(size(raw))
    pixdim = (q[10], voxsize..., time_step, 0, 0, 0)
    srow_x = ntuple(j -> srow[1, j], Val(4))
    srow_y = ntuple(j -> srow[2, j], Val(4))
    srow_z = ntuple(j -> srow[3, j], Val(4))

    hdr = if nifti2
        NIfTI2Header(SIZEOF_HDR2, NP2_MAGIC, eltype_to_int16(t), nibitpix(t), dim,
            intent_p1, intent_p2, intent_p3, pixdim, SIZEOF_HDR2 + 4,
            scl_slope, scl_inter, cal_max, cal_min, slice_duration, toffset,
            slice_start, slice_end, string_tuple(descrip, Val(80)), string_tuple(aux_file, Val(24)),
            (method2 || method3), method3, q[1], q[2], q[3],
            q[4], q[5], q[6], srow_x, srow_y, srow_z,
            slice_code, xyzt_units, intent_code, string_tuple(intent_name, Val(16)),
            to_dim_info(dim_info), ntuple(_ -> 0x00, Val(15)))
    else
        NIfTI1Header(SIZEOF_HDR1, string_tuple(data_type, Val(10)), string_tuple(db_name, Val(18)), extents, session_error,
            regular, to_dim_info(dim_info), dim, intent_p1, intent_p2,
            intent_p3, intent_code, eltype_to_int16(t), nibitpix(t),
            slice_start, pixdim, 352,
            scl_slope,
            scl_inter,
            slice_end,
            UInt8(slice_code),
            UInt8(xyzt_units),
            cal_max, cal_min, slice_duration,
            toffset, glmax, glmin, string_tuple(descrip, Val(80)), string_tuple(aux_file, Val(24)), (method2 || method3),
            method3, q[1], q[2], q[3],
            q[4], q[5], q[6], srow_x,
            srow_y, srow_z, string_tuple(intent_name, Val(16)), NP1_MAGIC)
    end
    NIVolume(hdr, extensions, raw)
end

"""
    NIVolume(data::AbstractArray, vol::NIVolume)

A new volume with `data` on the grid of `vol`, for example a result computed from `vol`.

The position, voxel sizes and other header fields and the extensions are copied from `vol`; the
first three dimensions of `data` should be those of `vol`. The scaling and the display range
(`cal_min`, `cal_max`) are reset, because they describe the values of `vol`. The intent is kept; set
`header.intent_code` if `data` has another meaning.
"""
function NIVolume(data::AbstractArray{<:Number}, vol::NIVolume)
    hdr = copy(vol.header)
    hdr.scl_slope = 1
    hdr.scl_inter = hdr.cal_min = hdr.cal_max = 0
    extensions = [NIfTIExtension(ex.ecode, copy(ex.edata)) for ex in vol.extensions]
    return niupdate(NIVolume(hdr, extensions, data))
end

# Validates the header of a volume and updates it to match the volume's contents
function niupdate(vol::NIVolume{T,N,R}) where {T,N,R}
    vol.header isa NIfTI1Header && check_nifti1_size(size(vol.raw))
    vol.header.dim = to_dim_i16(size(vol.raw))
    # A Bool volume is stored as UInt8, unless the header asks for one bit per voxel (DT_BINARY)
    S = eltype(R) === Bool && vol.header.datatype != 1 ? UInt8 : eltype(R)
    vol.header.datatype = eltype_to_int16(S)
    vol.header.bitpix = nibitpix(S)
    vol.header.vox_offset = vol.header.sizeof_hdr + 4 + mapreduce(esize, +, vol.extensions; init=0)
    vol
end

# Avoid method ambiguity
write(io::Base64.Base64EncodePipe, vol::NIVolume{UInt8,1}) = invoke(write, (IO, NIVolume{UInt8,1}), io, vol)

# Write a NIfTI file
function write(io::IO, vol::NIVolume)
    hdr = niupdate(vol).header
    # Header and volume go to one file, also if the volume was read from .hdr/.img
    if hdr isa NIfTI1Header
        hdr.magic = NP1_MAGIC
    else
        hdr.magic = NP2_MAGIC
    end
    write(io, hdr)
    write(io, vol.extensions)
    if eltype(vol.raw) == Bool
        mask = collect(vol.raw) # its axes start at 1, which the conversions below need
        hdr.datatype == 1 ? write(io, BitArray(mask)) : write(io, Array{UInt8}(mask))
    else
        # `write` of a NIVolume would add its header
        write(io, vol.raw isa NIVolume ? collect(vol.raw) : vol.raw)
    end
end

"""
    niwrite(path::AbstractString, vol::NIVolume)   

Write a NIVolume to a file specified by `path`.

A `Bool` volume is written as `UInt8`, which other programs can read, and is read back as `UInt8`;
`vol.raw .!= 0` is a mask again. For one bit per voxel (`DT_BINARY`), which few programs support,
set `vol.header.datatype = 1` before writing. A volume read from such a file has it set and is
written the same way.

A volume that the header cannot describe, for example with an unsupported element type or more than
7 dimensions, is an error and leaves an existing file at `path` unchanged.
"""
function niwrite(path::AbstractString, vol::NIVolume)
    niupdate(vol) # throws before `open` empties the file
    if split(path, ".")[end] == "gz"
        open(io -> write(io, vol), GzipCompressorStream, path, "w")
    else
        open(io -> write(io, vol), path, "w")
    end
    return nothing
end

# Read header from a NIfTI file
function read_header(io::IO)
    header_size = peek(io, Int32)
    if header_size == SIZEOF_HDR1 || bswap(header_size) == SIZEOF_HDR1
        header, swapped = read(io, NIfTI1Header)
        #error("This is not a NIfTI-1 file")
        return header, swapped
    end

    if header_size == SIZEOF_HDR2 || bswap(header_size) == SIZEOF_HDR2
        header, swapped = read(io, NIfTI2Header)
        #error("This is not a NIfTI-1 file")
        return header, swapped
    end
    error("This is not a NIfTI file")
end

# Open a NIfTI file and read all but the volume. The returned stream is at the start of the volume.
function open_data(file::AbstractString, mode::AbstractString)
    io = niopen(file, mode)
    try
        hdr, swapped = read_header(io)
        if hdr.magic === NP1_MAGIC || hdr.magic === NP2_MAGIC
            # in Float64, because the difference is not always exact in Float32
            ex = read_extensions(io, Float64(hdr.vox_offset) - hdr.sizeof_hdr - 4, swapped)
            return io, hdr, swapped, ex
        end
        # In a .hdr/.img pair the extensions end with the .hdr file. An ANALYZE header has none.
        rest = hdr.magic === NI1_MAGIC || hdr.magic === NI2_MAGIC ? read(io) : UInt8[]
        ex = length(rest) < 4 ? NIfTIExtension[] :
             read_extensions(IOBuffer(rest), length(rest) - 4, swapped, false)
        close(io)
        io = niopen(hdr_to_img(file), mode)
        # counted from the start of the .img file
        hdr.vox_offset > 0 && skip(io, trunc(Int, hdr.vox_offset))
        return io, hdr, swapped, ex
    catch
        close(io)
        rethrow()
    end
end

# Look for a gzip header in an IOStream
function isgz(io::IO)
    try
        ret = read(io, UInt8) == 0x1F && read(io, UInt8) == 0x8B
        seekstart(io)
        ret
    catch err
        if isa(err, EOFError)
            @debug "reading the file resulted in an EOF error and \nthe end of the file was read.\nNo more data was available to read from the filestream.\nIt is likely that the file was corrupted or is empty (0 bytes)."
            rethrow(err)
        end
    end
end

"""
    niread(file; mmap=false, mode="r")

Read a NIfTI file to a NIVolume. Set `mmap=true` to memory map the volume of an uncompressed file.
With `mode="r+"`, changes of `raw` are then written to the file. Do not `niwrite` a memory-mapped
volume to its own file, because this can destroy the data.
"""
function niread(file::AbstractString; mmap::Bool=false, mode::AbstractString="r")
    io, hdr, swapped, ex = open_data(file, mode)
    try
        vol = read_volume(io, to_eltype(hdr.datatype), to_dimensions(hdr.dim), mmap)
        if swapped && sizeof(eltype(vol)) > 1
            return NIVolume(hdr, ex, mappedarray(ntoh, hton, vol))
        else
            return NIVolume(hdr, ex, vol)
        end
    finally
        close(io)
    end
end

"""
    niread(file, NIVolume{T,N}; mmap=false)

Read a NIfTI file to a `NIVolume{T,N,Array{T,N}}`, whatever type the file stores. The return type
does not depend on the file, so this method works in programs built with `juliac --trim`.

`T` is the element type of the scaled data: `Float32`, `Float64`, `ComplexF32` or `ComplexF64`.
The stored values are converted to `T` in `raw`, and indexing the volume applies `scl_slope` and
`scl_inter`, as for `niread(file)`. Reading complex data to a real `T` is an error.

A file with fewer than `N` dimensions gets trailing dimensions of size 1. A file with more
dimensions is an error, unless the additional ones have size 1.

`mmap=true` needs an uncompressed file in native byte order that stores the type `T`.

```julia
vol = niread("phase.nii.gz", NIVolume{Float32,3})
```
"""
function niread(file::AbstractString, ::Type{NIVolume{T,N}}; mmap::Bool=false) where {T,N}
    T === Float32 || T === Float64 || T === ComplexF32 || T === ComplexF64 ||
        throw(ArgumentError("the element type has to be Float32, Float64, ComplexF32 or ComplexF64"))
    io, hdr, swapped, ex = open_data(file, "r")
    try
        raw = read_data(io, hdr, Array{T,N}; swapped=swapped, mmap=mmap)
        return niupdate(NIVolume(hdr, ex, raw))
    finally
        close(io)
    end
end

"""
    niread(file, NIfTI.NIfTIHeader)

Read only the header of a NIfTI file, without its volume and extensions. The result is a
`NIfTI1Header` or a `NIfTI2Header`, whichever the file has.
"""
function niread(file::AbstractString, ::Type{NIfTIHeader})
    io = niopen(file, "r")
    try
        return first(read_header(io))
    finally
        close(io)
    end
end

# Allow file to be indexed like an array, but with indices yielding scaled data
@inline getindex(f::NIVolume{T}, idx::Vararg{Int}) where {T} =
    f.header.scl_slope == zero(typeof(f.header.scl_slope)) ?
    convert(T, getindex(f.raw, idx...,)) :
    convert(T, getindex(f.raw, idx...,) * f.header.scl_slope + f.header.scl_inter)

# Indexing returns scaled data, so writing through it would need the inverse scaling
Base.setindex!(::NIVolume, v, idx...) =
    error("NIVolume is read-only through indexing, because vol[...] returns scaled values ",
          "(raw * scl_slope + scl_inter). Write stored values to vol.raw, ",
          "or create a new NIVolume from an array.")

add1(x::Union{AbstractArray{T},T}) where {T<:Integer} = x + 1
add1(::Colon) = Colon()

"""
    vox(f::NIVolume, args...,)

Get the value of a voxel from volume `f`, scaled by slope and intercept given in header, with 0-based indexing.
`args` are the voxel indices and the length should be the number of dimensions in `f`.
"""
@inline vox(f::NIVolume, args...,) = getindex(f, map(add1, args)...,)

size(f::NIVolume) = size(f.raw)
size(f::NIVolume, d) = size(f.raw, d)
ndims(f::NIVolume) = ndims(f.raw)
length(f::NIVolume) = length(f.raw)
lastindex(f::NIVolume) = lastindex(f.raw)
# With linear indexing `sum` adds pairwise, which keeps the precision of Float32
Base.IndexStyle(::Type{NIVolume{T,N,R}}) where {T,N,R<:AbstractArray} = IndexStyle(R)

# Compile common calls when the package is installed, not on their first use
precompile(niread, (String,))
for N in (3, 4)
    precompile(niread, (String, Type{NIVolume{Float32,N}}))
    precompile(NIVolume, (Array{Float32,N},))
    precompile(niwrite, (String, NIVolume{Float32,N,Array{Float32,N}}))
end

end
