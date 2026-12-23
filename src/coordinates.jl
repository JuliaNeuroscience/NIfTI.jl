
@inline function _det(r11, r12, r13, r21, r22, r23, r31, r32, r33)
    r11 * r22 * r33 -
    r11 * r32 * r23 -
    r21 * r12 * r33 +
    r21 * r32 * r13 +
    r31 * r12 * r23 -
    r31 * r22 * r13
end

@inline function _mul_trace(
    x11, x12, x13, x21, x22, x23, x31, x32, x33,
    y11, y12, y13, y21, y22, y23, y31, y32, y33
)

    return (x11 * y11 + x12 * y21 + x13 * y31) +  # z11
           (x21 * y12 + x22 * y22 + x23 * y32) +  # z22
           (x31 * y13 + x32 * y23 + x33 * y33)    # z33
end

# 4x4 affine from its first three rows, given row by row; the last row is [0 0 0 1]
function _affine44(::Type{T}, r::Vararg{Real,12}) where {T}
    m = zeros(T, 4, 4)
    for i in 1:3, j in 1:4
        m[i, j] = r[4 * (i - 1) + j]
    end
    m[4, 4] = 1
    return m
end

get_sform(x) = get_sform(Float32, x)
get_sform(::Type{T}, x::NIVolume) where {T<:AbstractFloat} = get_sform(T, x.header)
function get_sform(::Type{T}, hdr::NIfTIHeader) where {T<:AbstractFloat}
    if hdr.sform_code > 0
        return _affine44(T, hdr.srow_x..., hdr.srow_y..., hdr.srow_z...)
    else
        # TODO there's no sform in this case, should we just throw an error?
        return nothing
    end
end

get_qform(x) = get_qform(Float32, x)
get_qform(::Type{T}, x::NIVolume) where {T<:AbstractFloat} = get_qform(T, x.header)
function get_qform(::Type{T}, hdr::NIfTIHeader) where {T<:AbstractFloat}
    if hdr.qform_code <= 0
        z = zero(hdr.pixdim[1])
        return _affine44(T,
            hdr.pixdim[2], z, z, z,
            z, hdr.pixdim[3], z, z,
            z, z, hdr.pixdim[4], z)
    else
        dx = hdr.pixdim[2]
        dy = hdr.pixdim[3]
        # aka qfac left handedness
        if hdr.pixdim[1] < 0  
            dz = -hdr.pixdim[4]
        else
            dz = hdr.pixdim[4]
        end
        # compute at least in the precision of the header
        F = promote_type(T, typeof(hdr.quatern_b))
        b = F(hdr.quatern_b)
        c = F(hdr.quatern_c)
        d = F(hdr.quatern_d)
        b2 = b*b
        c2 = c*c
        d2 = d*d
        a = 1 - b2 - c2 - d2
        if a < 1.e-7
            a = 1 / sqrt(b2 + c2 + d2)
            b *= a
            c *= a
            d *= a       # normalize (b,c,d) vector
            a = zero(a)  # a = 0 ==> 180 degree rotation
        else
            a = sqrt(a)   # angle = 2*arccos(a)
        end
        return _affine44(T,
            (a*a+b*b-c*c-d*d)*dx,  (2*b*c-2*a*d)*dy,      (2*b*d+2*a*c)*dz,     hdr.qoffset_x,
            (2*b*c+2*a*d)*dx,      (a*a+c*c-b*b-d*d)*dy,  (2*c*d-2*a*b)*dz,     hdr.qoffset_y,
            (2*b*d-2*a*c)*dx,      (2*c*d+2*a*b)*dy,      (a*a+d*d-c*c-b*b)*dz, hdr.qoffset_z)
    end
end
"""
    getaffine([T=Float32,] x::NIVolume)

Gets a 4x4 affine transformation volume's header's sform
"""
getaffine(x::NIVolume) = getaffine(Float32, x)
getaffine(::Type{T}, x::NIVolume) where {T<:AbstractFloat} = getaffine(T, x.header)

# Convert a NIfTI header to a 4x4 affine transformation matrix
"""
    getaffine([T=Float32,] hdr::NIfTIHeader)

Gets a 4x4 affine transformation matrix with element type `T` from a header's sform, or from its
qform if there is no sform. `Float64` keeps the precision of a NIfTI-2 header.
"""
getaffine(hdr::NIfTIHeader) = getaffine(Float32, hdr)
function getaffine(::Type{T}, hdr::NIfTIHeader) where {T<:AbstractFloat}
    if hdr.sform_code > 0
        return _affine44(T, hdr.srow_x..., hdr.srow_y..., hdr.srow_z...)
    else
        return get_qform(T, hdr)
    end
end

"""
    mat44_to_quatern(affine)

Qform parameters `(b, c, d, x, y, z, dx, dy, dz, qfac)` of a 4x4 or 3x4 affine, as in
`nifti_mat44_to_quatern` of nifti1_io. Shear is removed by a polar decomposition.
"""
function mat44_to_quatern(affine::AbstractMatrix)
    size(affine, 1) in (3, 4) && size(affine, 2) == 4 || error("affine matrix must be 3x4 or 4x4")
    R = Matrix{Float64}(view(affine, 1:3, 1:3))
    # the voxel sizes are the column norms; an empty column becomes a unit axis
    vs = zeros(3)
    for j in 1:3
        n = hypot(R[1, j], R[2, j], R[3, j])
        if n == 0
            R[:, j] .= 0
            R[j, j] = n = 1.0
        end
        vs[j] = n
        R[:, j] ./= n
    end
    P = _polar(R)
    # a left-handed rotation gets qfac -1 and its third column negated
    qfac = _det3(P) > 0 ? 1.0 : -1.0
    P[:, 3] .*= qfac
    r11, r12, r13 = P[1, 1], P[1, 2], P[1, 3]
    r21, r22, r23 = P[2, 1], P[2, 2], P[2, 3]
    r31, r32, r33 = P[3, 1], P[3, 2], P[3, 3]
    a = r11 + r22 + r33 + 1
    if a > 0.5
        a = 0.5 * sqrt(a)
        b = 0.25 * (r32 - r23) / a
        c = 0.25 * (r13 - r31) / a
        d = 0.25 * (r21 - r12) / a
    else
        xd = 1 + r11 - (r22 + r33)
        yd = 1 + r22 - (r11 + r33)
        zd = 1 + r33 - (r11 + r22)
        if xd > 1
            b = 0.5 * sqrt(xd)
            c = 0.25 * (r12 + r21) / b
            d = 0.25 * (r13 + r31) / b
            a = 0.25 * (r32 - r23) / b
        elseif yd > 1
            c = 0.5 * sqrt(yd)
            b = 0.25 * (r12 + r21) / c
            d = 0.25 * (r23 + r32) / c
            a = 0.25 * (r13 - r31) / c
        else
            d = 0.5 * sqrt(zd)
            b = 0.25 * (r13 + r31) / d
            c = 0.25 * (r23 + r32) / d
            a = 0.25 * (r21 - r12) / d
        end
        if a < 0
            a, b, c, d = -a, -b, -c, -d
        end
    end
    return (b, c, d, Float64(affine[1, 4]), Float64(affine[2, 4]), Float64(affine[3, 4]),
            vs[1], vs[2], vs[3], qfac)
end

_det3(M) = _det(M[1, 1], M[1, 2], M[1, 3], M[2, 1], M[2, 2], M[2, 3], M[3, 1], M[3, 2], M[3, 3])

_rownorm(A) = maximum(sum(abs, A; dims=2))
# sqrt(rownorm * colnorm), with separate roots so that the product cannot overflow
_normscale(A) = sqrt(_rownorm(A)) * sqrt(maximum(sum(abs, A; dims=1)))

_cross(a, b) = [a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1]]

# inv(X)' of a 3x3 matrix, its cofactors over the determinant (zero if singular, as in nifti1_io)
function _invt3(X)
    d = _det3(X)
    d == 0 && return zeros(3, 3)
    c1, c2, c3 = X[:, 1], X[:, 2], X[:, 3]
    hcat(_cross(c2, c3), _cross(c3, c1), _cross(c1, c2)) ./ d
end

# The rotation nearest to a 3x3 matrix (nifti_mat33_polar of nifti1_io): Newton
# iteration X = (gam*X + inv(X)'/gam) / 2 with Higham's scaling while far from it
function _polar(A::Matrix{Float64})
    X = copy(A)
    # force the matrix to be nonsingular
    while _det3(X) == 0
        g = 1e-5 * (0.001 + _rownorm(X))
        for i in 1:3
            X[i, i] += g
        end
    end
    dif = 1.0
    for k in 1:101
        Y = _invt3(X)
        gam = dif > 0.3 ? sqrt(_normscale(Y) / _normscale(X)) : 1.0
        Z = 0.5 .* (gam .* X .+ Y ./ gam)
        dif = sum(abs, Z .- X)
        X = Z
        (k > 100 || dif < 3.0e-6) && break
    end
    X
end

"""
    function setaffine(h::NIfTIHeader, affine::Array{T,2}) where {T}

Set the affine of a `NIfTIHeader` to 4x4 affine matrix `affine`. The qform
(quaternion, offsets, `qfac` and voxel sizes) is set to match the sform.
"""
function setaffine(h::NIfTIHeader, affine::Array{T,2}) where {T}
    size(affine, 1) == size(affine, 2) == 4 ||
        error("affine matrix must be 4x4")
    affine[4, 1] == affine[4, 2] == affine[4, 3] == 0 && affine[4, 4] == 1 ||
        error("last row of affine matrix must be [0 0 0 1]")
    h.qform_code = one(Int16)
    h.sform_code = one(Int16)
    b, c, d, x, y, z, dx, dy, dz, qfac = mat44_to_quatern(affine)
    h.pixdim = (qfac, dx, dy, dz, h.pixdim[5], h.pixdim[6], h.pixdim[7], h.pixdim[8])
    h.quatern_b = b
    h.quatern_c = c
    h.quatern_d = d
    h.qoffset_x = x
    h.qoffset_y = y
    h.qoffset_z = z
    h.srow_x = (affine[1, 1], affine[1, 2], affine[1, 3], affine[1, 4])
    h.srow_y = (affine[2, 1], affine[2, 2], affine[2, 3], affine[2, 4])
    h.srow_z = (affine[3, 1], affine[3, 2], affine[3, 3], affine[3, 4])
    h
end

"""
    orientation(img)::Tuple{Symbol,Symbol,Symbol}

Returns a tuple providing the orientation of a NIfTI image.
"""
orientation(x) = orientation(x.header)
function orientation(hdr::NIfTIHeader)
    if hdr.sform_code > 0
        return @inbounds _dir2ori(
            hdr.srow_x[1], hdr.srow_x[2], hdr.srow_x[3],
            hdr.srow_y[1], hdr.srow_y[2], hdr.srow_y[3],
            hdr.srow_z[1], hdr.srow_z[2], hdr.srow_z[3]
        )
    elseif hdr.qform_code <= 0
        return @inbounds _dir2ori(
            hdr.pixdim[2], 0, 0,
            0, hdr.pixdim[3], 0,
            0, 0, hdr.pixdim[4]
        )
    else
        dx = hdr.pixdim[2]
        dy = hdr.pixdim[3]
        # aka qfac left handedness
        if hdr.pixdim[1] < 0  
            dz = -hdr.pixdim[4]
        else
            dz = hdr.pixdim[4]
        end
        b = hdr.quatern_b
        c = hdr.quatern_c
        d = hdr.quatern_d
        b2 = b*b
        c2 = c*c
        d2 = d*d
        a = 1 - b2 - c2 - d2
        if a < 1.e-7
            a = 1 / sqrt(b2 + c2 + d2)
            b *= a
            c *= a
            d *= a       # normalize (b,c,d) vector
            a = zero(a)  # a = 0 ==> 180 degree rotation
        else
            a = sqrt(a)   # angle = 2*arccos(a)
        end
        return _dir2ori(
            (a*a+b*b-c*c-d*d)*dx,  (2*b*c-2*a*d)*dy,      (2*b*d+2*a*c)*dz,
            (2*b*c+2*a*d)*dx,      (a*a+c*c-b*b-d*d)*dy,  (2*c*d-2*a*b)*dz,
            (2*b*d-2*a*c)*dx,      (2*c*d+2*a*b)*dy,      (a*a+d*d-c*c-b*b)*dz,
        )
    end
end

_encoding_name(x) = _encoding_name(Int(x))
@inline function _encoding_name(x::Int)
    if x === 1
        return :left
    elseif x === -1
        return :right
    elseif x === 2
        return :posterior
    elseif x === -2
        return :anterior
    elseif x === 3
        return :inferior
    elseif x === -3
        return :superior
    else
        error("$x does not map to a dimension name.")
    end
end

function _dir2ori(xi, xj, xk, yi, yj, yk, zi, zj, zk)
    # Normalize column vectors to get unit vectors along each ijk-axis
    # normalize i axis
    val = sqrt(xi*xi + yi*yi + zi*zi)
    if val == 0
        error("Invalid rotation directions.")
    end
    xi /= val
    yi /= val
    zi /= val

    # normalize j axis
    val = sqrt(xj*xj + yj*yj + zj*zj)
    if val == 0
        error("Invalid rotation directions.")
    end
    xj /= val
    yj /= val
    zj /= val

    # orthogonalize j axis to i axis, if needed
    val = xi*xj + yi*yj + zi* zj  # dot product between i and j
    if abs(val) > .0001
        xj -= val*xi
        yj -= val*yi
        zj -= val*zi

        val = sqrt(xj*xj + yj*yj + zj*zj)  # must renormalize
        if val == 0
            error("The first and second dimensions cannot be parallel.")
        end
        xj /= val
        yj /= val
        zj /= val
    end

    # normalize k axis; if it is zero, make it the cross product i x j
    val = sqrt(xk*xk + yk*yk + zk*zk)
    if val == 0
        xk = yi*zj-zi*yj
        yk = zi*xj-zj*xi
        zk = xi*yj-yi*xj
    else
        xk = xk/val
        yk = yk/val
        zk = zk/val
    end

    # orthogonalize k to i
    val = xi*xk + yi*yk + zi*zk  # dot product between i and k
    if abs(val) > 0.0001
        xk -= val*xi
        yk -= val*yi
        zk -= val*zi

        # must renormalize
        val = sqrt(xk*xk + yk*yk + zk*zk)
        if val == 0
            return 0  # I think this is suppose to be an error output
        end
        xk /= val
        yk /= val
        zk /= val
    end

    # orthogonalize k to j */
    val = xj*xk + yj*yk + zj*zk  # dot product between j and k
    if abs(val) > 0.0001
        xk -= val*xj
        yk -= val*yj
        zk -= val*zj

        val = sqrt(xk*xk + yk*yk + zk*zk)
        if val == 0
            return 0  # bad
        end
        xk /= val
        yk /= val
        zk /= val
    end

    # at this point Q is the rotation matrix from the (i,j,k) to (x,y,z) axes
    detQ = _det(xi, xj, xk, yi, yj, yk, zi, zj, zk)
    # if( detQ == 0.0 ) return ; /* shouldn't happen unless user is a DUFIS */

    # Build and test all possible +1/-1 coordinate permutation matrices P;
    # then find the P such that the rotation matrix M=PQ is closest to the
    # identity, in the sense of M having the smallest total rotation angle.

    # Despite the formidable looking 6 nested loops, there are
    # only 3*3*3*2*2*2 = 216 passes, which will run very quickly.
    vbest = -666
    ibest = pbest=qbest=rbest= 1
    jbest = 2
    kbest = 3
    for (i, j, k) in ((1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1))
        for p in (-1, 1)           # p,q,r are -1 or +1
            for q in (-1, 1)       # and go into rows 1,2,3
                for r in (-1, 1)
                    p11, p12, p13 = _nval_other_zero(i, p)
                    p21, p22, p23 = _nval_other_zero(j, q)
                    p31, p32, p33 = _nval_other_zero(k, r)
                    #=
                    P[1,i] = p
                    P[2,j] = q
                    P[3,k] = r
                    detP = det(P)  # sign of permutation
                    =#
                    detP = _det(p11, p12, p13, p21, p22, p23, p31, p32, p33)
                    # doesn't match sign of Q
                    if detP * detQ >= 0.0
                        # angle of M rotation = 2.0 * acos(0.5 * sqrt(1.0 + trace(M)))
                        # we want largest trace(M) == smallest angle == M nearest to I
                        val = _mul_trace(
                            p11, p12, p13, p21, p22, p23, p31, p32, p33,
                            xi, xj, xk, yi, yj, yk, zi, zj, zk
                        )
                        if val > vbest
                            vbest = val
                            ibest = i
                            jbest = j
                            kbest = k
                            pbest = p
                            qbest = q
                            rbest = r
                        end
                    end
                end
            end
        end
    end
    # At this point ibest is 1 or 2 or 3; pbest is -1 or +1; etc.

    # The matrix P that corresponds is the best permutation approximation
    # to Q-inverse; that is, P (approximately) takes (x,y,z) coordinates
    # to the (i,j,k) axes.

    # For example, the first row of P (which contains pbest in column ibest)
    # determines the way the i axis points relative to the anatomical
    # (x,y,z) axes.  If ibest is 2, then the i axis is along the y axis,
    # which is direction P2A (if pbest > 0) or A2P (if pbest < 0).

    # So, using ibest and pbest, we can assign the output code for
    # the i axis.  Mutatis mutandis for the j and k axes, of course.

    return (_encoding_name(ibest*pbest), _encoding_name(jbest*qbest), _encoding_name(kbest*rbest))
end

@inline function _nval_other_zero(n, val)
    if n === 1
        return val, 0, 0
    elseif n === 2
        return 0, val, 0
    else
        return 0, 0, val
    end
end


