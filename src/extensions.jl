
# The registered extension codes (NIFTI_ECODE_* in nifti1_io.h); any other code is :Ignore
const ECODES = (
    Int32(2) => :DICOM,
    Int32(4) => :AFNI,
    Int32(6) => :Comment,
    Int32(8) => :XCEDE,
    Int32(10) => :JimDimInfo,
    Int32(12) => :WorkflowFWDS,
    Int32(14) => :Freesurfer,
    Int32(16) => :PyPickly,
    Int32(18) => :MindIdent,
    Int32(20) => :BValue,
    Int32(22) => :SphericalDirection,
    Int32(24) => :DTComponent,
    Int32(26) => :SHCDegreeOrder,
    Int32(28) => :Voxbo,
    Int32(30) => :Caret,
    Int32(32) => :CIfTI,
    Int32(34) => :VariableFrameTiming,
    Int32(38) => :Eval,
    Int32(40) => :Matlab,
    Int32(42) => :Quantiphyse,
    Int32(44) => :MRS,
)

function to_ecode(x::Int32)
    for (code, name) in ECODES
        code === x && return name
    end
    return :Ignore
end

function ecode_to_int(x::Symbol)
    for (code, name) in ECODES
        name === x && return code
    end
    return Int32(0)
end

"""
    NIfTIExtension

* `ecode::Int32`: extension code that can be interpreted used `ecode(::NIfTIExtension)`
* `edata::Vector{UInt8}`: raw data with no byte-swapping
"""
struct NIfTIExtension
    ecode::Int32
    edata::Vector{UInt8}
end

"""
    NIfTI Extension Codes

* Ignore
* DICOM: intended for raw DICOM attributes
* AFNI: Robert W Cox: rwcox@nih.gov https://afni.nimh.nih.gov/afni
* Comment: plain ASCII text only
* XCEDE: http://www.nbirn.net/Resources/Users/Applications/xcede/index.html
* JIMDimInfo: Dimensionalinformation for the JIM software (XML format)
* WorkflowFWDS:
* Freesurfer:
* PyPickle: embedded Python objects
* MiNDIdent: LONI MiND codes: http://www.loni.ucla.edu/twiki/bin/view/Main/MiND
* BValue
* SphericalDirection
* DTComponent
* SHCDegreeOrder
* Voxbo: www.voxbo.org
* Caret: http://brainvis.wustl.edu/wiki/index.php/Caret:Documentation
* CIfTI
* VariableFrameTiming
* AgilentProcpar
* Eval
* Matlab
* Quantiphyse
* MRS: NIfTI-MRS metadata (JSON)
"""
ecode(x::NIfTIExtension) = to_ecode(x.ecode)
ecode(x::Vector{NIfTIExtension}) = map(ecode, x)


"""
    esize(ex::NIfTIExtension)

On-disk size of an extension in bytes: the 8 bytes of `esize` and `ecode` plus
`edata`, rounded up to a multiple of 16. `write` pads `edata` with zero bytes.
"""
esize(ex::NIfTIExtension) = (8 + length(ex.edata) + 15) & ~15

# Reads the extender and the extensions in the `n` bytes between it and the volume. `swapped` states
# that the byte order of the file is not the native one; it does not apply to `edata`. Without
# `strict`, reading ends at the first invalid size instead of an error.
function read_extensions(io, n, swapped::Bool=false, strict::Bool=true)
    ret = NIfTIExtension[]
    eof(io) && return ret
    extender = ltoh(read(io, Int32)) # nonzero lowest byte: extensions follow
    left = n > 0 ? trunc(Int, n) : 0
    # NIfTI.jl 0.6.3 and older wrote the size of the first extension here, and a wrong vox_offset
    strict && extender & 0xff != 1 && 8 <= extender <= left + 4 &&
        error("no valid header extender, the file may come from NIfTI.jl 0.6.3 or older")
    while extender & 0xff != 0 && left >= 8
        esize = read(io, Int32)
        ecode = read(io, Int32)
        if swapped
            esize, ecode = bswap(esize), bswap(ecode)
        end
        left -= 8
        esize == 0 && break # zero padding
        0 <= esize - 8 <= left ||
            (strict ? error("invalid header extension with a size of $esize bytes") : break)
        push!(ret, NIfTIExtension(ecode, read!(io, Array{UInt8}(undef, esize - 8))))
        left -= esize - 8
    end
    left > 0 && skip(io, left) # the volume starts at vox_offset
    return ret
end

# The extender (1,0,0,0 if extensions follow, else 0,0,0,0) and the extensions;
# returns the number of bytes written
function write(io::IO, x::Vector{NIfTIExtension})
    n = write(io, UInt8[!isempty(x), 0, 0, 0])
    for ex in x
        n += write(io, Int32(esize(ex)))
        n += write(io, ex.ecode)
        n += write(io, ex.edata)
        n += write(io, zeros(UInt8, esize(ex) - 8 - length(ex.edata)))
    end
    n
end

