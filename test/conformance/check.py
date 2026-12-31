"""Compare how NIfTI.jl and nibabel read and write NIfTI files.

check.py write SRC              write files with nibabel
check.py check SRC DST          compare them with the files that roundtrip.jl wrote to DST
check.py check-values SRC DST   the same without the header fields, for copies by another program
"""
import sys
from functools import partial
from itertools import product
from pathlib import Path

import nibabel as nib
import numpy as np
from nibabel.nifti1 import Nifti1Extension, Nifti1PairHeader
from nibabel.nifti2 import Nifti2PairHeader

FORMATS = {
    ("n1", ".hdr"): (nib.Nifti1Pair, Nifti1PairHeader),
    ("n1", ".nii"): (nib.Nifti1Image, nib.Nifti1Header),
    ("n1", ".nii.gz"): (nib.Nifti1Image, nib.Nifti1Header),
    ("n2", ".hdr"): (nib.Nifti2Pair, Nifti2PairHeader),
    ("n2", ".nii"): (nib.Nifti2Image, nib.Nifti2Header),
    ("n2", ".nii.gz"): (nib.Nifti2Image, nib.Nifti2Header),
}
TYPES = "u1 i1 i2 u2 i4 u4 i8 u8 f4 f8 c8 c16".split()
QFORM = np.array([[0, -2, 0, 10], [1.5, 0, 0, -20], [0, 0, -3, 30.5], [0, 0, 0, 1]])  # qfac -1
SFORM = np.array([[1.5, 0.1, 0, -7], [0, 2, 0.2, 8], [0.3, 0, 3, 9.25], [0, 0, 0, 1]])
# shape, qform, sform, scaling, extensions
CASES = {
    "plain": ((4, 3, 2), None, None, None, []),
    "qform": ((4, 3, 2), QFORM, None, (2, -1), []),
    "sform": ((4, 3, 2), None, SFORM, None, [(6, b"a comment")]),
    "both": ((4, 3, 2, 5), QFORM, SFORM, (0.5, 3), [(44, b'{"a": 1}'), (4, b"x" * 40)]),
}


def write(src):
    for (version, ext), dtype, order, case in product(FORMATS, TYPES, "<>", CASES):
        image, header = FORMATS[version, ext]
        shape, qform, sform, scaling, extensions = CASES[case]
        hdr = header(endianness=order)
        hdr.set_data_dtype(np.dtype(dtype).newbyteorder(order))
        hdr.set_data_shape(shape)
        hdr.set_zooms([1.5, 2, 3, 0.7][: len(shape)])
        hdr.set_xyzt_units("mm", "sec")
        hdr.set_dim_info(freq=1, phase=0)
        hdr.set_intent("t test", (12,), name="contrast")
        hdr["descrip"], hdr["aux_file"] = "a description", "aux.txt"
        hdr["cal_min"], hdr["cal_max"], hdr["toffset"] = -1.5, 20, 0.25
        hdr.set_qform(qform, int(qform is not None))
        hdr.set_sform(sform, int(sform is not None))
        hdr.extensions.extend(Nifti1Extension(*e) for e in extensions)
        # negative values, or values close to the maximum of an unsigned type
        data = -np.arange(np.prod(shape), dtype=dtype).reshape(shape)
        img = image(data * (1 - 2j) if dtype[0] == "c" else data, None, hdr)
        if scaling:  # the constructor resets it
            img.header.set_slope_inter(*scaling)
        img.to_filename(src / f"{version}-{dtype}-{'le' if order == '<' else 'be'}-{case}{ext}")


def differences(ref, copy, values, header):
    """What differs between an image, its copy, and the image of its scaled values."""
    # niwrite makes a single file of a pair, unused elements of dim may be 0 or 1, and nibabel moves
    # the scaling from the header to dataobj
    skip = {"magic", "vox_offset", "dim", "scl_slope", "scl_inter"}
    for key in sorted(set(ref.header.keys()) - skip) if header else ():
        if ref.header[key].tolist() != copy.header[key].tolist():
            yield f"{key} is {copy.header[key]} instead of {ref.header[key]}"
    a, b = ref.dataobj, copy.dataobj
    if (a.slope, a.inter) != (b.slope, b.inter):
        yield f"scaling is {b.slope, b.inter} instead of {a.slope, a.inter}"
    if a.shape != b.shape or not np.array_equal(a.get_unscaled(), b.get_unscaled()):
        yield "stored data"
    if a.shape != values.shape or not np.allclose(np.asarray(a), np.asarray(values.dataobj), rtol=1e-6):
        yield "scaled data"
    a, b = ([(e.get_code(), e.get_content()) for e in i.header.extensions] for i in (ref, copy))
    if a != b:
        yield f"extensions are {b} instead of {a}"
    if not np.allclose(ref.affine, copy.affine, atol=1e-5):
        yield f"affine is\n{copy.affine}\ninstead of\n{ref.affine}"
    # without a qform and an sform, nibabel uses an affine of its own instead of method 1
    codes = ref.header["qform_code"] + ref.header["sform_code"]
    affine = ref.affine if codes > 0 else np.diag([*ref.header.get_zooms()[:3], 1])
    if not np.allclose(affine, values.affine, atol=1e-5):
        yield f"getaffine is\n{values.affine}\ninstead of\n{affine}"


def check(src, dst, header=True):
    files = [f for f in sorted(src.iterdir()) if f.suffix != ".img"]
    failed = 0
    for file in files:
        images = map(nib.load, (file, dst / f"{file.name}.nii", dst / f"{file.name}-values.nii.gz"))
        found = [f"{file.name}: {text}" for text in differences(*images, header)]
        failed += bool(found)
        print(*found, sep="\n", end="\n" if found else "")
    print(f"{len(files)} files, {failed} with differences")
    return failed > 0 or not files


if __name__ == "__main__":
    commands = {"write": write, "check": check, "check-values": partial(check, header=False)}
    sys.exit(commands[sys.argv[1]](*map(Path, sys.argv[2:])))
