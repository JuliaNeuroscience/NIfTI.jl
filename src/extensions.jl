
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

# Read and discard, because gzip streams do not skip
skip_bytes(io, n) = read(io, max(trunc(Int, n), 0))

function read_extensions(io, n)
    ret = NIfTIExtension[]
    if eof(io)
        return ret
    else
        b1 = read(io, UInt8)
        # GZIP doesn't skip so we read and throw away
        read(io, UInt8)
        read(io, UInt8)
        read(io, UInt8)
        if b1 === zero(UInt8)
            skip_bytes(io, n) # the volume starts at vox_offset
            return ret
        else
            counter = 0
            while counter < (n - 1)
                esize = read(io, Int32)
                ec = read(io, Int32)
                push!(ret, NIfTIExtension(ec, read!(io, Array{UInt8}(undef, esize - 8))))
                counter += esize
            end
            return ret
        end
    end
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

