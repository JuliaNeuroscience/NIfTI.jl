
function read_volume(
    io::TranscodingStream{GzipDecompressor},
    ::Type{T},
    dim::Tuple{Vararg{Any,N}},
    map::Bool,
) where {T,N}

    if T === Bool
        A = BitArray{N}
    else
        A = Array{T,N}
    end
    if map
        close(io)
        error("cannot mmap a gzipped NIfTI file")
    else
        return T === Bool ? read_bits!(io, A(undef, dim)) : read!(io, A(undef, dim))
    end
end

function read_volume(io, ::Type{T}, dim::Tuple{Vararg{Any,N}}, map::Bool) where {T,N}
    if T === Bool
        A = BitArray{N}
    else
        A = Array{T,N}
    end
    if map
        return Mmap.mmap(io, A, dim)
    else
        return T === Bool ? read_bits!(io, A(undef, dim)) : read!(io, A(undef, dim))
    end
end

"""
    NIfTI.read_data(io, header, Array{T,N}; swapped=false, mmap=false)

Read the volume that starts at the position of `io` to an `Array{T,N}`. The stored values are
converted to `T` and not scaled. `swapped` states that the byte order of the file is not the native
one. See [`niread`](@ref) for the rules on `T`, `N` and `mmap`.
"""
function read_data(io::IO, hdr, ::Type{Array{T,N}}; swapped::Bool=false, mmap::Bool=false) where {T,N}
    dim = to_dimensions(hdr, Val(N))
    dt = Int(hdr.datatype)
    T <: Real && dt in (32, 1792) && throw(ArgumentError("cannot read complex data to a real element type"))
    if mmap
        dt == eltype_to_int16(T) && !swapped ||
            throw(ArgumentError("mmap needs a file that stores the requested element type in native byte order"))
        return read_volume(io, T, dim, true)
    end
    A = Array{T,N}(undef, dim)
    v = vec(A) # the code below is compiled once for all N
    # One call per datatype, so that each is compiled for a known type
    dt == 1 ? read_bits!(io, v) :
    dt == 2 ? read_as!(io, v, UInt8, swapped) :
    dt == 4 ? read_as!(io, v, Int16, swapped) :
    dt == 8 ? read_as!(io, v, Int32, swapped) :
    dt == 16 ? read_as!(io, v, Float32, swapped) :
    dt == 32 ? read_as!(io, v, ComplexF32, swapped) :
    dt == 64 ? read_as!(io, v, Float64, swapped) :
    dt == 256 ? read_as!(io, v, Int8, swapped) :
    dt == 512 ? read_as!(io, v, UInt16, swapped) :
    dt == 768 ? read_as!(io, v, UInt32, swapped) :
    dt == 1024 ? read_as!(io, v, Int64, swapped) :
    dt == 1280 ? read_as!(io, v, UInt64, swapped) :
    dt == 1792 ? read_as!(io, v, ComplexF64, swapped) :
    throw(ArgumentError("unsupported NIfTI datatype"))
    return A
end

# Read values stored as S to A. Values of another type are converted in blocks, to save memory.
function read_as!(io::IO, A::Vector{T}, ::Type{S}, swapped::Bool) where {T,S}
    S === T && return read_native!(io, A, swapped)
    buffer = S[]
    for block in Iterators.partition(eachindex(A), 2^16)
        copyto!(A, first(block), read_native!(io, resize!(buffer, length(block)), swapped))
    end
    return A
end

# Read DT_BINARY, one bit per voxel, lowest bit first. `read!` of a BitArray needs a multiple of 8 bytes.
function read_bits!(io::IO, A::AbstractArray)
    bytes = read!(io, Vector{UInt8}(undef, cld(length(A), 8)))
    for i in eachindex(A)
        A[i] = (bytes[(i-1)>>3+1] >> ((i - 1) & 7)) & 0x01
    end
    return A
end

function read_native!(io::IO, A::Vector, swapped::Bool)
    read!(io, A)
    return swapped ? map!(ntoh, A, A) : A
end

function niopen(file::AbstractString, mode)
    io = open(file, mode)
    try
        return niopen(io)
    catch
        close(io)
        rethrow()
    end
end
function niopen(io)
    if isgz(io)
        return GzipDecompressorStream(io)
    else
        return io
    end
end

