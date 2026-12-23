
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
        return read!(io, A(undef, dim))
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
        return read!(io, A(undef, dim))
    end
end

"""
    NIfTI.read_data(io, header, Array{T,N}; swapped=false)

Read the volume that starts at the position of `io` to an `Array{T,N}`. The stored values are
converted to `T` and not scaled. `swapped` states that the byte order of the file is not the native
one. See [`niread`](@ref) for the rules on `T` and `N`.
"""
function read_data(io::IO, hdr, ::Type{Array{T,N}}; swapped::Bool=false) where {T,N}
    A = Array{T,N}(undef, to_dimensions(hdr, Val(N)))
    v = vec(A) # the code below is compiled once for all N
    # One call per datatype, so that each is compiled for a known type
    dt = Int(hdr.datatype)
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

# Read values stored as S to A, in blocks if they have to be converted
function read_as!(io::IO, A::Vector{T}, ::Type{S}, swapped::Bool) where {T,S}
    S <: Complex && T <: Real && throw(ArgumentError("cannot read complex data to a real element type"))
    if S === T
        read!(io, A)
        swapped && map!(ntoh, A, A)
        return A
    end
    buffer = Vector{S}(undef, min(length(A), 2^16))
    for start in 1:2^16:length(A)
        resize!(buffer, min(length(A) - start + 1, 2^16))
        read!(io, buffer)
        for (i, x) in enumerate(buffer)
            A[start+i-1] = swapped ? ntoh(x) : x
        end
    end
    return A
end

# Read DT_BINARY, one bit per voxel, lowest bit first
function read_bits!(io::IO, A::Vector)
    bytes = read!(io, Vector{UInt8}(undef, cld(length(A), 8)))
    for i in eachindex(A)
        A[i] = (bytes[(i-1)>>3+1] >> ((i - 1) & 7)) & 0x01
    end
    return A
end

# Memory-map the volume that starts at the position of `io`
function mmap_data(io::IO, hdr, ::Type{Array{T,N}}; swapped::Bool=false) where {T,N}
    io isa IOStream || throw(ArgumentError("cannot mmap a gzipped NIfTI file"))
    hdr.datatype == eltype_to_int16(T) && !swapped ||
        throw(ArgumentError("mmap needs a file that stores the requested element type in native byte order"))
    return Mmap.mmap(io, Array{T,N}, to_dimensions(hdr, Val(N)))
end

niopen(file::AbstractString, mode) = niopen(open(file, mode))
function niopen(io)
    if isgz(io)
        return GzipDecompressorStream(io)
    else
        return io
    end
end

