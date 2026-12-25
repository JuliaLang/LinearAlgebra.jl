# This file is a part of Julia. License is MIT: https://julialang.org/license

"""
Linear algebra module. Provides array arithmetic,
matrix factorizations and other linear algebra related
functionality.
"""
module LinearAlgebra

import Base: \, /, //, *, ^, +, -, ==
import Base: USE_BLAS64, abs, acos, acosh, acot, acoth, acsc, acsch, adjoint, asec, asech,
    asin, asinh, atan, atanh, axes, big, broadcast, cbrt, ceil, cis, collect, conj, convert,
    copy, copy!, copyto!, copymutable, cos, cosh, cot, coth, csc, csch, eltype, exp, fill!, floor,
    getindex, hcat, getproperty, imag, inv, invpermuterows!, isapprox, isequal, isone, iszero,
    IndexStyle, kron, kron!, length, log, map, ndims, one, oneunit, parent, permutecols!,
    permutedims, permuterows!, power_by_squaring, promote_rule, real, isreal, sec, sech, setindex!,
    show, similar, sin, sincos, sinh, size, sqrt, strides, stride, tan, tanh, transpose, trunc,
    typed_hcat, vec, view, zero, CartesianIndex
import Base: AbstractArray, AbstractMatrix, Array, Matrix
using Base: IndexLinear, promote_eltype, promote_op, print_matrix,
    @propagate_inbounds, reduce, typed_hvcat, typed_vcat, require_one_based_indexing,
    splat, BitInteger
using Base.Checked: checked_mul
using Base.Broadcast: Broadcasted, broadcasted
using Base.PermutedDimsArrays: CommutativeOps
using OpenBLAS_jll
using libblastrampoline_jll
import Libdl

export
# Modules
    BLAS,
    LAPACK,

# Types
    Adjoint,
    Bidiagonal,
    BunchKaufman,
    BunchPivot,
    Cholesky,
    CholeskyPivoted,
    ColumnNorm,
    Diagonal,
    Eigen,
    Factorization,
    GeneralizedEigen,
    GeneralizedSVD,
    GeneralizedSchur,
    Hermitian,
    Hessenberg,
    LDLt,
    LDLtPivoted,
    LQ,
    LU,
    LowerTriangular,
    NoPivot,
    QR,
    QRPivoted,
    RowMaximum,
    RowNonZero,
    SVD,
    Schur,
    SymTridiagonal,
    Symmetric,
    Transpose,
    Tridiagonal,
    UniformScaling,
    UnitLowerTriangular,
    UnitUpperTriangular,
    UpperHessenberg,
    UpperTriangular,


# Functions
    adjoint!,
    # adjoint, # exported by Base
    axpby!,
    axpy!,
    bunchkaufman!,
    bunchkaufman,
    cholesky!,
    cholesky,
    cond,
    condskeel,
    copy_adjoint!,
    copy_transpose!,
    # copyto!, # exported by Base
    copytrito!,
    cross,
    det,
    diag,
    diagind,
    diagm,
    diagview,
    dot,
    eigen!,
    eigen,
    eigmax,
    eigmin,
    eigvals!,
    eigvals,
    eigvecs,
    factorize,
    givens,
    hermitianpart!,
    hermitianpart,
    hessenberg!,
    hessenberg,
    isdiag,
    ishermitian,
    isposdef!,
    isposdef,
    issuccess,
    issymmetric,
    istril,
    istriu,
    # kron!, # exported by Base
    # kron, # exported by Base
    ldiv!,
    ldlt!,
    ldlt,
    lmul!,
    logabsdet,
    logdet,
    lowrankdowndate!,
    lowrankdowndate,
    lowrankupdate!,
    lowrankupdate,
    lq!,
    lq,
    lu!,
    lu,
    lyap,
    mul!,
    norm,
    normalize!,
    normalize,
    nullspace,
    opnorm,
    ordschur!,
    ordschur,
    pinv,
    qr!,
    qr,
    rank,
    rdiv!,
    reflect!,
    rmul!,
    rotate!,
    schur!,
    schur,
    svd!,
    svd,
    svdvals!,
    svdvals,
    sylvester,
    tr,
    transpose!,
    # transpose, # exported by Base
    tril!,
    tril,
    triu!,
    triu,


# Operators
    # \, # exported by Base
    # /, # exported by Base

# Constants
    I

# not exported, but public names
public AbstractTriangular,
        Givens,
        aliasparts,
        checkaliasing,
        checkoverlap,
        checksquare,
        deepmightalias,
        lmulinplace,
        rmulinplace,
        haszero,
        hermitian,
        hermitian_type,
        isbanded,
        nonzeroinds,
        nzcols,
        nzrows,
        peakflops,
        symmetric,
        symmetric_type,
        zeroslike,
        fillstored!,
        fillband!,
        uplo

const BlasFloat = Union{Float64,Float32,ComplexF64,ComplexF32}
const BlasReal = Union{Float64,Float32}
const BlasComplex = Union{ComplexF64,ComplexF32}

if USE_BLAS64
    const BlasInt = Int64
else
    const BlasInt = Int32
end


abstract type Algorithm end
struct DivideAndConquer <: Algorithm end
struct QRIteration <: Algorithm end
struct RobustRepresentations <: Algorithm end

# Pivoting strategies for matrix factorization algorithms.
abstract type PivotingStrategy end

"""
    NoPivot

Pivoting is not performed. This is the default strategy for [`cholesky`](@ref) and
[`qr`](@ref) factorizations. Note, however, that other matrix factorizations such as the LU
factorization may fail without pivoting, and may also be numerically unstable for
floating-point matrices in the face of roundoff error. In such cases, this pivot strategy
is mainly useful for pedagogical purposes.
"""
struct NoPivot <: PivotingStrategy end

"""
    RowNonZero

First non-zero element in the remaining rows is chosen as the pivot element.

Beware that for floating-point matrices, the resulting LU algorithm is numerically unstable
— this strategy is mainly useful for comparison to hand calculations (which typically use
this strategy) or for other algebraic types (e.g. rational numbers) not susceptible to
roundoff errors. Otherwise, the default `RowMaximum` pivoting strategy should be generally
preferred in Gaussian elimination.

Note that the [element type](@ref eltype) of the matrix must admit an [`iszero`](@ref)
method.
"""
struct RowNonZero <: PivotingStrategy end

"""
    RowMaximum

A row (and potentially also column) pivot is chosen based on a maximum property.
This is the default strategy for LU factorization and for pivoted Cholesky factorization
(though [`NoPivot`] is the default for [`cholesky`](@ref)).

In the LU case, the maximum-magnitude element within the current column in the remaining
rows is chosen as the pivot element. This is sometimes referred to as the "partial
pivoting" algorithm. In this case, the [element type](@ref eltype) of the matrix must admit
an [`abs`](@ref) method, whose result type must admit a [`<`](@ref) method.

In the Cholesky case, the maximal element among the remaining diagonal elements is
chosen as the pivot element. This is sometimes referred to as the "diagonal pivoting"
algorithm, and leads to _complete pivoting_ (i.e., of both rows and columns by the same
permutation). In this case, the (real part of the) [element type](@ref eltype) of the
matrix must admit a [`<`](@ref) method.
"""
struct RowMaximum <: PivotingStrategy end

"""
    ColumnNorm

The column with the maximum norm is used for subsequent computation. This is used for
pivoted QR factorization.

Note that the [element type](@ref eltype) of the matrix must admit [`norm`](@ref) and
[`abs`](@ref) methods, whose respective result types must admit a [`<`](@ref) method.
"""
struct ColumnNorm <: PivotingStrategy end

"""
    BunchPivot

Block diagonal pivoting strategy for symmetric tridiagonal matrices, used by the
[`ldlt`](@ref) factorization. At each step, either a `1×1` or a `2×2` diagonal block is
chosen as the pivot, but rows and columns are never interchanged, so that the tridiagonal
structure is preserved. This is the diagonal pivoting method underlying the
[`bunchkaufman`](@ref) factorization, specialized to tridiagonal matrices, for which no
interchanges are necessary; the resulting [`LDLtPivoted`](@ref) factorization is thus a
memory-efficient equivalent of a [`BunchKaufman`](@ref) factorization.

The pivot size is chosen according to the simplified pivoting strategy of Bunch and Marcia
(Algorithm A1 in the reference below), which only requires local information. With
`α = (√5 - 1)/2`, the current diagonal entries `a₁ = S[k,k]` and `a₂ = S[k+1,k+1]`, the
off-diagonal entries `b₂ = S[k+1,k]` and `b₃ = S[k+2,k+1]` (or `b₃ = 0` if `k+1 == n`), and
`Δ = a₁*a₂ - b₂^2`, a `1×1` pivot `a₁` is chosen if

```
abs(a₁*a₂) ≥ α*abs2(b₂)  or  abs(Δ) ≤ α*abs(a₁*b₃)  or  abs(b₂*Δ) ≤ α*abs(a₁^2*b₃),
```

and otherwise the `2×2` pivot `S[k:k+1,k:k+1]`, which is then guaranteed to be nonsingular.
This choice bounds the element growth, which makes the factorization numerically stable also
for indefinite matrices, where [`NoPivot`](@ref) may fail or be unstable.

Note that the [element type](@ref eltype) of the matrix must admit [`abs`](@ref) and
[`abs2`](@ref) methods, whose result types must admit a [`<`](@ref) method.

# References
J. R. Bunch and R. F. Marcia, "A simplified pivoting strategy for symmetric tridiagonal
matrices", Numerical Linear Algebra with Applications 13 (2006), 865-867.
"""
struct BunchPivot <: PivotingStrategy end

using Base: DimOrInd

# Check that stride of matrix/vector is 1
# Writing like this to avoid splatting penalty when called with multiple arguments,
# see PR 16416
"""
    stride1(A) -> Int

Return the distance between successive array elements
in dimension 1 in units of element size.

# Examples
```jldoctest
julia> A = [1,2,3,4]
4-element Vector{Int64}:
 1
 2
 3
 4

julia> LinearAlgebra.stride1(A)
1

julia> B = view(A, 2:2:4)
2-element view(::Vector{Int64}, 2:2:4) with eltype Int64:
 2
 4

julia> LinearAlgebra.stride1(B)
2
```
"""
stride1(x) = stride(x,1)
stride1(x::Array) = 1
stride1(x::DenseArray) = stride(x, 1)::Int

@inline chkstride1(A...) = _chkstride1(true, A...)
@noinline _chkstride1(ok::Bool) = ok || error("matrix does not have contiguous columns")
@inline _chkstride1(ok::Bool, A, B...) = _chkstride1(ok & (stride1(A) == 1), B...)

# Subtypes of StridedArrays that satisfy certain properties on their strides
# Similar to Base.RangeIndex, but only include range types where the step is statically known to be non-zero
const IncreasingRangeIndex = Union{BitInteger, AbstractUnitRange{<:BitInteger}}
const NonConstRangeIndex = Union{IncreasingRangeIndex, StepRange{<:BitInteger, <:BitInteger}}
# StridedArray subtypes for which _fullstride2(::T) === true is known from the type
DenseOrStridedReshapedReinterpreted{T,N} =
    Union{DenseArray{T,N}, Base.StridedReshapedArray{T,N}, Base.StridedReinterpretArray{T,N}}
# Similar to Base.StridedSubArray, except with a NonConstRangeIndex instead of a RangeIndex
StridedSubArrayStandard{T,N,A<:DenseOrStridedReshapedReinterpreted,
    I<:Tuple{Vararg{Union{NonConstRangeIndex, Base.ReshapedUnitRange, Base.AbstractCartesianIndex}}}} = Base.StridedSubArray{T,N,A,I}
StridedArrayStdSubArray{T,N} = Union{DenseOrStridedReshapedReinterpreted{T,N},StridedSubArrayStandard{T,N}}
# Similar to Base.StridedSubArray, except with a IncreasingRangeIndex instead of a RangeIndex
StridedSubArrayIncr{T,N,A<:DenseOrStridedReshapedReinterpreted,
    I<:Tuple{Vararg{Union{IncreasingRangeIndex, Base.ReshapedUnitRange, Base.AbstractCartesianIndex}}}} = Base.StridedSubArray{T,N,A,I}
StridedArrayStdSubArrayIncr{T,N} = Union{DenseOrStridedReshapedReinterpreted{T,N},StridedSubArrayIncr{T,N}}
# These subarrays have a stride of 1 along the first dimension
StridedSubArrayAUR{T,N,A<:DenseOrStridedReshapedReinterpreted,
    I<:Tuple{AbstractUnitRange{<:BitInteger}}} = Base.StridedSubArray{T,N,A,I}
StridedArrayStride1{T,N} = Union{DenseOrStridedReshapedReinterpreted{T,N},StridedSubArrayIncr{T,N}}
# StridedMatrixStride1 may typically be forwarded to LAPACK methods
StridedMatrixStride1{T} = StridedArrayStride1{T,2}

"""
    LinearAlgebra.checksquare(A)

Checks whether a matrix is square, returning its common dimension if it is the case, or throwing a DimensionMismatch error otherwise.
For multiple arguments, return a vector.

# Examples
```jldoctest
julia> A = fill(1, (4,4)); B = fill(1, (5,5));

julia> LinearAlgebra.checksquare(A, B)
2-element Vector{Int64}:
 4
 5
```
"""
function checksquare(A)
    sizeA = size(A)
    length(sizeA) == 2 || throw(DimensionMismatch(lazy"input is not a matrix: dimensions are $sizeA"))
    sizeA[1] == sizeA[2] || throw(DimensionMismatch(lazy"matrix is not square: dimensions are $sizeA"))
    return sizeA[1]
end

checksquare(A...) = [checksquare(a) for a in A]

function char_uplo(uplo::Symbol)
    if uplo === :U
        return 'U'
    elseif uplo === :L
        return 'L'
    else
        throw_uplo()
    end
end

"""
    sym_uplo(uplo::Char)

Return the `Symbol` corresponding the `uplo` by checking for validity.
"""
function sym_uplo(uplo::Char)
    # This method is called by other packages, and isn't used within LinearAlgebra
    # It's retained here for backward compatibility.
    if uplo == 'U'
        return :U
    elseif uplo == 'L'
        return :L
    else
        throw_uplo()
    end
end
"""
    _sym_uplo(uplo::Char)

Return the `Symbol` corresponding to `uplo` without checking for validity.
See also `sym_uplo`, which checks for validity.
"""
_sym_uplo(uplo::Char) = uplo == 'U' ? (:U) : (:L)

@noinline throw_uplo() = throw(ArgumentError("uplo argument must be either :U (upper) or :L (lower)"))

"""
    ldiv!(Y, A, B) -> Y

Compute `A \\ B` in-place and store the result in `Y`, returning the result.

The argument `A` should *not* be a matrix.  Rather, instead of matrices it should be a
factorization object (e.g. produced by [`factorize`](@ref) or [`cholesky`](@ref)).
The reason for this is that factorization itself is both expensive and typically allocates memory
(although it can also be done in-place via, e.g., [`lu!`](@ref)),
and performance-critical situations requiring `ldiv!` usually also require fine-grained
control over the factorization of `A`.

!!! note
    Certain structured matrix types, such as `Diagonal` and `UpperTriangular`, are permitted, as
    these are already in a factorized form

# Examples
```jldoctest
julia> A = [1 2.2 4; 3.1 0.2 3; 4 1 2];

julia> B = [1, 2.5, 3];

julia> Y = similar(B); # use similar since there is no need to read from it

julia> ldiv!(Y, qr(A), B); # you may also try qr!(A) to further reduce allocation

julia> Y ≈ A \\ B
true
```
"""
ldiv!(Y, A, B)

"""
    ldiv!(A, B)

Compute `A \\ B` in-place and overwriting `B` to store the result.

The argument `A` should *not* be a matrix.  Rather, instead of matrices it should be a
factorization object (e.g. produced by [`factorize`](@ref) or [`cholesky`](@ref)).
The reason for this is that factorization itself is both expensive and typically allocates memory
(although it can also be done in-place via, e.g., [`lu!`](@ref)),
and performance-critical situations requiring `ldiv!` usually also require fine-grained
control over the factorization of `A`.

!!! note
    Certain structured matrix types, such as `Diagonal` and `UpperTriangular`, are permitted, as
    these are already in a factorized form

# Examples
```jldoctest
julia> A = [1 2.2 4; 3.1 0.2 3; 4 1 2];

julia> B = [1, 2.5, 3];

julia> B0 = copy(B); # a backup copy to facilitate testing

julia> ldiv!(lu(A), B); # you may also try lu!(A) to further reduce allocation

julia> B ≈ A \\ B0
true
```
"""
ldiv!(A, B)


"""
    rdiv!(A, B)

Compute `A / B` in-place and overwriting `A` to store the result.

The argument `B` should *not* be a matrix.  Rather, instead of matrices it should be a
factorization object (e.g. produced by [`factorize`](@ref) or [`cholesky`](@ref)).
The reason for this is that factorization itself is both expensive and typically allocates memory
(although it can also be done in-place via, e.g., [`lu!`](@ref)),
and performance-critical situations requiring `rdiv!` usually also require fine-grained
control over the factorization of `B`.

!!! note
    Certain structured matrix types, such as `Diagonal` and `UpperTriangular`, are permitted, as
    these are already in a factorized form
"""
rdiv!(A, B)

"""
    copy_oftype(A, T)

Creates a copy of `A` with eltype `T`. No assertions about mutability of the result are
made. When `eltype(A) == T`, then this calls `copy(A)` which may be overloaded for custom
array types. Otherwise, this calls `convert(AbstractArray{T}, A)`.
"""
copy_oftype(A::AbstractArray{T}, ::Type{T}) where {T} = copy(A)
copy_oftype(A::AbstractArray{T,N}, ::Type{S}) where {T,N,S} = convert(AbstractArray{S,N}, A)

"""
    copymutable_oftype(A, T)

Copy `A` to a mutable array with eltype `T` based on `similar(A, T)`.

The resulting matrix typically has similar algebraic structure as `A`. For
example, supplying a tridiagonal matrix results in another tridiagonal matrix.
In general, the type of the output corresponds to that of `similar(A, T)`.

In LinearAlgebra, mutable copies (of some desired eltype) are created to be passed
to in-place algorithms (such as `ldiv!`, `rdiv!`, `lu!` and so on). If the specific
algorithm is known to preserve the algebraic structure, use `copymutable_oftype`.
If the algorithm is known to return a dense matrix (or some wrapper backed by a dense
matrix), then use `copy_similar`.

See also: `Base.copymutable`, `copy_similar`.
"""
copymutable_oftype(A::AbstractArray, ::Type{S}) where {S} = copyto!(similar(A, S), A)

"""
    copy_similar(A, T)

Copy `A` to a mutable array with eltype `T` based on `similar(A, T, size(A))`.

Compared to `copymutable_oftype`, the result can be more flexible. In general, the type
of the output corresponds to that of the three-argument method `similar(A, T, size(A))`.

See also: `copymutable_oftype`.
"""
copy_similar(A::AbstractArray, ::Type{T}) where {T} = copyto!(similar(A, T, size(A)), A)

"""
    _rhs_eltype(B)

The element type of the right-hand side `B` of a solve that needs to promote the matrix (or
factorization) to the type of the solution, which requires `one`/`oneunit` of the element
type of `B` and hence a concrete element type. Throws an `ArgumentError` for an abstract
element type, instead of failing with a `MethodError` for `one(Any)` in the solver.
"""
function _rhs_eltype(B::AbstractArray)
    T = eltype(B)
    isconcretetype(T) && return T
    throw(ArgumentError(lazy"the right-hand side has the abstract element type $T. Convert it to a concrete element type first, e.g. with `convert(AbstractArray{S}, B)` for a suitable `S`, such as `S = mapreduce(typeof, promote_type, B)`"))
end

"""
    _valeltype(A)

Return `eltype(A)` if it is concrete (or `A` is empty). Otherwise, return the type obtained
by promoting the types of all values stored in `A`, as seen through `getindex`, such that
elements that are not referenced by a wrapper like `Symmetric` are ignored.

This is used to determine the element type of the copy of `A` that is passed to in-place
factorizations when `eltype(A)` is abstract, e.g., `Real` or `Number`.
"""
_valeltype(A::AbstractArray{T}) where {T} =
    (isconcretetype(T) || isempty(A)) ? T : mapreduce(typeof, promote_type, A)

"""
    BandIndex(band, index)

Represent a Cartesian index as a linear index along a band.
This type is primarily meant to index into a specific band without branches,
so, for best performance, `band` should be a compile-time constant.
"""
struct BandIndex
    band :: Int
    index :: Int
end
function _torowcol(b::BandIndex)
    (; band, index) = b
    minband0, maxband0 = minmax(band,0)
    row = index - minband0
    col = index + maxband0
    row, col
end
CartesianIndex(b::BandIndex) = CartesianIndex{2}(b)
CartesianIndex{2}(b::BandIndex) = CartesianIndex{2}(_torowcol(b))
function BandIndex(c::CartesianIndex{2})
    row, col = Tuple(c)
    band = col - row
    index = min(row, col)
    BandIndex(band, index)
end
function Base.to_indices(A, inds, t::Tuple{BandIndex, Vararg})
    to_indices(A, inds, (_torowcol(first(t))..., Base.tail(t)...))
end
function Base.checkbounds(::Type{Bool}, A::AbstractMatrix, b::BandIndex)
    checkbounds(Bool, A, _torowcol(b)...)
end
function Base.checkbounds(A::Broadcasted, b::BandIndex)
    checkbounds(A, CartesianIndex(b))
end

include("adjtrans.jl")
include("transpose.jl")

include("exceptions.jl")
include("generic.jl")

include("blas.jl")
include("sparse_interface.jl")
include("matmul.jl")
include("lapack.jl")

include("dense.jl")
include("tridiag.jl")
include("triangular.jl")

include("factorization.jl")
include("eigen.jl")
include("svd.jl")
include("symmetric.jl")
include("cholesky.jl")
include("lu.jl")
include("bunchkaufman.jl")
include("diagonal.jl")
include("symmetriceigen.jl")
include("bidiag.jl")
include("uniformscaling.jl")
include("qr.jl")
include("lq.jl")
include("hessenberg.jl")
include("abstractq.jl")
include("givens.jl")
include("special.jl")
include("bitarray.jl")
include("ldlt.jl")
include("schur.jl")
include("structuredbroadcast.jl")
include("deprecated.jl")

const ⋅ = dot
const × = cross
export ⋅, ×

function _uppercase(c::Char)
    if c ∈ ('N', 'T', 'C', 'H', 'S')
        return c
    elseif c ∈ ('n', 't', 'c', 'h', 's')
        return c - 32
    else
        throw(ArgumentError("Unsupported character."))
    end
end
_isuppercase(c::Char) = c ∈ ('N', 'T', 'C', 'H', 'S')
function _lowercase(c::Char)
    if c ∈ ('n', 't', 'c', 'h', 's')
        return c
    elseif c ∈ ('N', 'T', 'C', 'H', 'S')
        return c + 32
    else
        throw(ArgumentError("Unsupported character."))
    end
end
# Separate the char corresponding to the wrapper from that corresponding to the uplo
# In most cases, the former may be constant-propagated, while the latter usually can't be.
# This improves type-inference in wrap for Symmetric/Hermitian matrices
# A WrapperChar is equivalent to `isuppertri ? uppercase(wrapperchar) : lowercase(wrapperchar)`
struct WrapperChar <: AbstractChar
    wrapperchar :: Char
    isuppertri :: Bool
end
function Base.Char(w::WrapperChar)
    T = w.wrapperchar
    if T ∈ ('N', 'T', 'C') # known cases where isuppertri is true
        T
    else
        _isuppertri(w) ? _uppercase(T) : _lowercase(T)
    end
end
WrapperChar(c::Char) = WrapperChar(c, _isuppercase(c))
# The `AbstractChar` interface requires `codepoint` and construction from `UInt32`;
# generic char operations are built on top of these — e.g. `Base.uppercase`, which
# SparseArrays applies to the wrapper chars we pass to `generic_matvecmul!`.
Base.codepoint(w::WrapperChar) = codepoint(Char(w))
WrapperChar(n::UInt32) = WrapperChar(Char(n))
# We extract the wrapperchar so that the result may be constant-propagated
# This doesn't return a value of the same type on purpose
_uppercase(w::WrapperChar) = _uppercase(w.wrapperchar)
_lowercase(w::WrapperChar) = _lowercase(w.wrapperchar)
_isuppercase(w::WrapperChar) = w.isuppertri
_isuppertri(w::WrapperChar) = w.isuppertri
_isuppertri(x::AbstractChar) = _isuppercase(x) # compatibility with earlier Char-based implementation
_uplosym(x) = _isuppertri(x) ? (:U) : (:L)

wrapper_char(::AbstractArray) = 'N'
wrapper_char(::Adjoint) = 'C'
wrapper_char(::Adjoint{<:Real}) = 'T'
wrapper_char(::Transpose) = 'T'
wrapper_char(A::Hermitian) =  WrapperChar('H', A.uplo == 'U')
wrapper_char(A::Hermitian{<:Real}) = WrapperChar('S', A.uplo == 'U')
wrapper_char(A::Symmetric) = WrapperChar('S', A.uplo == 'U')

wrapper_char_NTC(A::AbstractArray) = _uppercase(wrapper_char(A)) == 'N'
wrapper_char_NTC(A::Union{StridedArray, Adjoint, Transpose}) = true
wrapper_char_NTC(A::Union{Symmetric, Hermitian}) = false

Base.@constprop :aggressive function wrap(A::AbstractVecOrMat, tA::AbstractChar)
    # merge the result of this before return, so that we can type-assert the return such
    # that even if the tmerge is inaccurate, inference can still identify that the
    # `_generic_matmatmul` signature still matches and doesn't require missing backedges
    tA_uc = _uppercase(tA)
    B = if tA_uc == 'N'
        A
    elseif tA_uc == 'T'
        transpose(A)
    elseif tA_uc == 'C'
        adjoint(A)
    elseif tA_uc == 'H'
        Hermitian(A, _uplosym(tA))
    elseif tA_uc == 'S'
        Symmetric(A, _uplosym(tA))
    end
    return B::AbstractVecOrMat
end

_unwrap(A::AbstractVecOrMat) = A

## convenience methods
## return only the solution of a least squares problem while avoiding promoting
## vectors to matrices.
_cut_B(x::AbstractVector, r::UnitRange) = length(x)  > length(r) ? x[r]   : x
_cut_B(X::AbstractMatrix, r::UnitRange) = size(X, 1) > length(r) ? X[r,:] : X

## append right hand side with zeros if necessary
_zeros(::Type{T}, B::AbstractVecOrMat, F::Factorization) where {T} = zeros(T, _ret_size(F, B))
# keep the array type of dense right hand sides
_zeros(::Type{T}, B::StridedVecOrMat, F::Factorization) where {T} = fill!(similar(B, T, _ret_size(F, B)), zero(T))

# destination type for matmul
# diagonal is special, as it does not change the structure of the other matrix
# we call similar without a size to preserve the type of the matrix wherever possible
# reroute through _matprod_dest_diag to allow specializing on the type of the StructuredMatrix
# without defining methods for both the orderings
_matprod_type(A, B) = promote_op(matprod, eltype(A), eltype(B))
matop_dest(::typeof(*), A, B::Diagonal) = _matprod_dest_diag(A, _matprod_type(A, B))
matop_dest(::typeof(*), A::Diagonal, B) = _matprod_dest_diag(B, _matprod_type(A, B))
matop_dest(::typeof(*), A::Diagonal, B::Diagonal) = similar(B, _matprod_type(A, B))
matop_dest(::typeof(*), A::Diagonal, B::AbstractVector) = similar(B, _matprod_type(A, B))
_matprod_dest_diag(A, TS) = similar(A, TS)
_matprod_dest_diag(A::HermOrSym, TS) = similar(parent(A), TS)
_matprod_dest_diag(A::UpperOrUnitUpperTriangular, TS) = UpperTriangular(similar(parent(A), TS))
_matprod_dest_diag(A::LowerOrUnitLowerTriangular, TS) = LowerTriangular(similar(parent(A), TS))
function _matprod_dest_diag(A::SymTridiagonal, TS)
    ev = similar(A.ev, TS)
    dv = similar(A.dv, TS)
    Tridiagonal(ev, dv, similar(ev))
end

# General fallback definition for handling under- and overdetermined system as well as square problems
# While this definition is pretty general, it does e.g. promote to common element type of lhs and rhs
# which is required by LAPACK but not SuiteSparse which allows real-complex solves in some cases. Hence,
# we restrict this method to only the LAPACK factorizations in LinearAlgebra.
# The definition is put here since it explicitly references all the Factorization structs so it has
# to be located after all the files that define the structs.
const LAPACKFactorizations{T,S} = Union{
    BunchKaufman{T,S},
    Cholesky{T,S},
    LQ{T,S},
    LU{T,S},
    QR{T,S},
    QRCompactWY{T,S},
    QRPivoted{T,S},
    SVD{T,<:Real,S}}

(\)(F::LAPACKFactorizations, B::AbstractVecOrMat) = ldiv(F, B)
(\)(F::AdjointFactorization{<:Any,<:LAPACKFactorizations}, B::AbstractVecOrMat) = ldiv(F, B)
(\)(F::TransposeFactorization{<:Any,<:LU}, B::AbstractVecOrMat) = ldiv(F, B)

# the scalar type underlying an element type: for array-valued elements (e.g. static vectors),
# that of their elements, recursively; otherwise the type itself
_scalartype(::Type{T}) where {T<:AbstractArray} = _scalartype(eltype(T))
_scalartype(::Type{T}) where {T} = T

function ldiv(F::Factorization, B::AbstractVecOrMat)
    require_one_based_indexing(B)
    m, n = size(F)
    if m != size(B, 1)
        throw(DimensionMismatch("arguments must have the same number of rows"))
    end

    # scalar type of the solution (the elements of `B` may themselves be vectors)
    TFB = typeof(zero(_scalartype(_rhs_eltype(B))) / oneunit(eltype(F)))
    # promote the numeric type of the factorization to that of the solution (e.g. `Float32` ->
    # `Float64`), but keep its units: `TFB` itself may carry different units than the factors
    TF = typeof(oneunit(eltype(F)) * one(TFB))
    FF = Factorization{TF}(F)

    # For wide problem we (often) compute a minimum norm solution. The solution
    # is larger than the right hand side so we use size(F, 2).
    TBB = typeof(zero(eltype(B)) / oneunit(eltype(F)))
    BB = _zeros(TBB, B, F)

    if n > size(B, 1)
        # Underdetermined
        copy!(view(BB, axes(B,1), ntuple(_->:, ndims(B)-1)...), B)
    else
        copy!(BB, B)
    end

    ldiv!(FF, BB)

    # For tall problems, we compute a least squares solution so only part
    # of the rhs should be returned from \ while ldiv! uses (and returns)
    # the complete rhs
    return _cut_B(BB, 1:n)
end
# disambiguate
(\)(F::LAPACKFactorizations{T}, B::VecOrMat{Complex{T}}) where {T<:BlasReal} =
    @invoke \(F::Factorization{T}, B::VecOrMat{Complex{T}})
(\)(F::AdjointFactorization{T,<:LAPACKFactorizations}, B::VecOrMat{Complex{T}}) where {T<:BlasReal} =
    ldiv(F, B)
(\)(F::TransposeFactorization{T,<:LU}, B::VecOrMat{Complex{T}}) where {T<:BlasReal} =
    ldiv(F, B)

const default_peakflops_size = Int === Int32 ? 2048 : 4096

"""
    LinearAlgebra.peakflops(n::Integer=4096; eltype::DataType=Float64, ntrials::Integer=3, parallel::Bool=false)

`peakflops` computes the peak flop rate of the computer by using double precision
[`gemm!`](@ref LinearAlgebra.BLAS.gemm!). By default, if no arguments are specified, it
multiplies two `Float64` matrices of size `n x n`, where `n = 4096`. If the underlying BLAS is using
multiple threads, higher flop rates are realized. The number of BLAS threads can be set with
[`BLAS.set_num_threads(n)`](@ref).

If the keyword argument `eltype` is provided, `peakflops` will construct matrices with elements
of type `eltype` for calculating the peak flop rate.

By default, `peakflops` will use the best timing from 3 trials. If the `ntrials` keyword argument
is provided, `peakflops` will use those many trials for picking the best timing.

If the keyword argument `parallel` is set to `true`, `peakflops` is run in parallel on all
the worker processors. The flop rate of the entire parallel computer is returned. When
running in parallel, only 1 BLAS thread is used. The argument `n` still refers to the size
of the problem that is solved on each processor.

!!! compat "Julia 1.1"
    This function requires at least Julia 1.1. In Julia 1.0 it is available from
    the standard library `InteractiveUtils`.
"""
function peakflops(n::Integer=default_peakflops_size; eltype::Type{ElType}=Float64, ntrials::Integer=3, parallel::Bool=false) where {ElType}
    t = zeros(Float64, ntrials)
    for i=1:ntrials
        a = ones(ElType,n,n)
        t[i] = @elapsed a2 = a*a
        @assert a2[1,1] == n
    end

    if parallel
        let Distributed = Base.require(Base.PkgId(
                Base.UUID((0x8ba89e20_285c_5b6f, 0x9357_94700520ee1b)), "Distributed"))
            nworkers = @invokelatest Distributed.nworkers()
            results = @invokelatest Distributed.pmap(peakflops, fill(n, nworkers))
            return sum(results)
        end
    else
        return 2*Float64(n)^3 / minimum(t)
    end
end


function versioninfo(io::IO=stdout)
    indent = "  "
    config = BLAS.get_config()
    build_flags = join(string.(config.build_flags), ", ")
    println(io, "BLAS: ", BLAS.libblastrampoline, " (", build_flags, ")")
    for lib in config.loaded_libs
        interface = uppercase(string(lib.interface))
        println(io, indent, "--> ", lib.libname, " (", interface, ")")
    end
    println(io, "Threading:")
    println(io, indent, "Threads.threadpoolsize() = ", Threads.threadpoolsize())
    println(io, indent, "Threads.maxthreadid() = ", Base.Threads.maxthreadid())
    println(io, indent, "LinearAlgebra.BLAS.get_num_threads() = ", BLAS.get_num_threads())
    println(io, "Relevant environment variables:")
    env_var_names = [
        ["JULIA_NUM_THREADS"],
        ["MKL_DYNAMIC"],
        ["MKL_NUM_THREADS"],
         # OpenBLAS has a hierarchy of environment variables for setting the
         # number of threads, see
         # https://github.com/xianyi/OpenBLAS/blob/c43ec53bdd00d9423fc609d7b7ecb35e7bf41b85/README.md#setting-the-number-of-threads-using-environment-variables
        ["OPENBLAS_NUM_THREADS", "GOTO_NUM_THREADS", "OMP_NUM_THREADS"],
    ]
    printed_at_least_one_env_var = false
    print_var(io, indent, name) = println(io, indent, name, " = ", ENV[name])
    for name in env_var_names
        for nm in name
            if haskey(ENV, nm)
                print_var(io, indent, nm)
                printed_at_least_one_env_var = true
                break
            end
        end
    end
    if !printed_at_least_one_env_var
        println(io, indent, "[none]")
    end
    return nothing
end

@static if Sys.isapple() && Sys.ARCH === :aarch64
    @noinline function _sysctl_str(name)
        size = Ref{Csize_t}()
        err = @ccall sysctlbyname(name::Cstring, C_NULL::Ptr{Cvoid}, size::Ref{Csize_t},
                                  C_NULL::Ptr{Cvoid}, 0::Csize_t)::Cint
        Base.systemerror("sysctlbyname", err != 0)

        str = Base._string_n(size[] - 1) # implicitly allocates trailing NUL byte
        err = @ccall sysctlbyname(name::Cstring, str::Ptr{UInt8}, size::Ptr{Csize_t},
                                    C_NULL::Ptr{Cvoid}, 0::Csize_t)::Cint
        Base.systemerror("sysctlbyname", err != 0)

        return str
    end

    @noinline function _sysctl_int32(name)
        value = Ref{Int32}(0)
        size = Ref{Csize_t}(sizeof(Int32))
        err = @ccall sysctlbyname(name::Cstring, value::Ptr{Cvoid}, size::Ref{Csize_t},
                                  C_NULL::Ptr{Cvoid}, 0::Csize_t)::Cint
        Base.systemerror("sysctlbyname", err != 0)
        return value[]
    end

    # When the cpu has efficiency cores, count all but those.
    # When the cpu does not, count all cores but 1
    const cpus_to_use = OncePerProcess{Int32}() do
        try
            # offset defaults to 1 to leave one core
            # free on devices without efficiency cores
            offset = Int32(1)
            # hw.nperflevels/hw.perflevel* only exist on Darwin ≥ 21 (macOS ≥ 12)
            count = _sysctl_int32("hw.physicalcpu")
            if parse(VersionNumber, _sysctl_str("kern.osrelease")) >= v"21"
                for i in 0:_sysctl_int32("hw.nperflevels")-1
                    _sysctl_str("hw.perflevel$i.name") == "Efficiency" || continue
                    offset = _sysctl_int32("hw.perflevel$i.physicalcpu")
                    break
                end
            elseif count > 1 && _sysctl_int32("hw.cpufamily") == 0x1b588bb3  # CPUFAMILY_ARM_FIRESTORM_ICESTORM (Apple M1)
                offset = Int32(4)  # the M1 has 4 efficiency cores
            end
            return min(Sys.EFFECTIVE_CPU_THREADS, count - offset)
        catch
            return Sys.EFFECTIVE_CPU_THREADS - 1
        end
    end
end

function lbt_openblas_onload_callback()
    # We don't use `BLAS.lbt_forward()` here because we don't want to take a lock on the config cache.
    verbose = parse(Bool, get(ENV, "LBT_VERBOSE", "false"))
    BLAS.lbt_forward_ccall(OpenBLAS_jll.libopenblas_path; clear=true, verbose)
    BLAS.check()

    # register a hook to disable BLAS threading
    Base.at_disable_library_threading(() -> BLAS.set_num_threads(1))

    # https://github.com/xianyi/OpenBLAS/blob/c43ec53bdd00d9423fc609d7b7ecb35e7bf41b85/README.md#setting-the-number-of-threads-using-environment-variables
    if !haskey(ENV, "OPENBLAS_NUM_THREADS") && !haskey(ENV, "GOTO_NUM_THREADS") && !haskey(ENV, "OMP_NUM_THREADS")
        @static if Sys.isapple() && Sys.ARCH === :aarch64
            nthreads = max(1, cpus_to_use())
        else
            nthreads = max(1, Sys.EFFECTIVE_CPU_THREADS ÷ 2)
        end
        BLAS.lbt_set_num_threads(nthreads)
    end
end

@static if isdefined(Libdl, :LazyLibraryCallback)
    # a `LazyLibraryCallback` is compiled by `--trim`, unlike a plain function
    struct LBTOpenBLASCallback <: Libdl.LazyLibraryCallback end
else
    struct LBTOpenBLASCallback <: Function end
end

(::LBTOpenBLASCallback)() = lbt_openblas_onload_callback()

function __init__()
    @atomic :monotonic BLAS._cancel_flag_setter = BLAS._CANCEL_UNKNOWN
    libblastrampoline_jll.add_dependency!(OpenBLAS_jll, libopenblas, LBTOpenBLASCallback())
end

end # module LinearAlgebra
