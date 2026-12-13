# This file is a part of Julia. License is MIT: https://julialang.org/license

## Broadcast styles
import Base.Broadcast
using Base.Broadcast: DefaultArrayStyle, Broadcasted

struct StructuredMatrixStyle{T} <: Broadcast.AbstractArrayStyle{2} end
StructuredMatrixStyle{T}(::Val{2}) where {T} = StructuredMatrixStyle{T}()
StructuredMatrixStyle{T}(::Val{N}) where {T,N} = Broadcast.DefaultArrayStyle{N}()

const StructuredMatrix{T} = Union{Diagonal{T},Bidiagonal{T},SymTridiagonal{T},Tridiagonal{T},
            LowerTriangular{T},UnitLowerTriangular{T},UpperTriangular{T},UnitUpperTriangular{T},
            UpperHessenberg{T},Symmetric{T},Hermitian{T}}
for ST in (Diagonal,Bidiagonal,SymTridiagonal,Tridiagonal,
            LowerTriangular,UnitLowerTriangular,UpperTriangular,UnitUpperTriangular,
            UpperHessenberg,Symmetric,Hermitian)
    @eval Broadcast.BroadcastStyle(::Type{<:$ST}) = $(StructuredMatrixStyle{ST}())
end

# Promotion of broadcasts between structured matrices. This is slightly unusual
# as we define them symmetrically. This allows us to have a fallback to DefaultArrayStyle{2}().
# Diagonal can cavort with all the other structured matrix types.
# Bidiagonal doesn't know if it's upper or lower, so it becomes Tridiagonal
Broadcast.BroadcastStyle(::StructuredMatrixStyle{Diagonal}, ::StructuredMatrixStyle{Diagonal}) =
    StructuredMatrixStyle{Diagonal}()
Broadcast.BroadcastStyle(::StructuredMatrixStyle{Diagonal}, ::StructuredMatrixStyle{Bidiagonal}) =
    StructuredMatrixStyle{Bidiagonal}()
Broadcast.BroadcastStyle(::StructuredMatrixStyle{Diagonal}, ::StructuredMatrixStyle{SymTridiagonal}) =
    StructuredMatrixStyle{SymTridiagonal}()
Broadcast.BroadcastStyle(::StructuredMatrixStyle{Diagonal}, ::StructuredMatrixStyle{Tridiagonal}) =
    StructuredMatrixStyle{Tridiagonal}()
Broadcast.BroadcastStyle(::StructuredMatrixStyle{Diagonal}, ::StructuredMatrixStyle{<:Union{LowerTriangular,UnitLowerTriangular}}) =
    StructuredMatrixStyle{LowerTriangular}()
Broadcast.BroadcastStyle(::StructuredMatrixStyle{Diagonal}, ::StructuredMatrixStyle{<:Union{UpperTriangular,UnitUpperTriangular}}) =
    StructuredMatrixStyle{UpperTriangular}()
Broadcast.BroadcastStyle(::StructuredMatrixStyle{Diagonal}, ::StructuredMatrixStyle{UpperHessenberg}) =
    StructuredMatrixStyle{UpperHessenberg}()
Broadcast.BroadcastStyle(::StructuredMatrixStyle{Diagonal}, ::StructuredMatrixStyle{Symmetric}) =
    StructuredMatrixStyle{Symmetric}()
Broadcast.BroadcastStyle(::StructuredMatrixStyle{Diagonal}, ::StructuredMatrixStyle{Hermitian}) =
    StructuredMatrixStyle{Hermitian}()

Broadcast.BroadcastStyle(::StructuredMatrixStyle{Bidiagonal}, ::StructuredMatrixStyle{Diagonal}) =
    StructuredMatrixStyle{Bidiagonal}()
Broadcast.BroadcastStyle(::StructuredMatrixStyle{Bidiagonal}, ::StructuredMatrixStyle{<:Union{Bidiagonal,SymTridiagonal,Tridiagonal}}) =
    StructuredMatrixStyle{Tridiagonal}()
Broadcast.BroadcastStyle(::StructuredMatrixStyle{Bidiagonal}, ::StructuredMatrixStyle{UpperHessenberg}) =
    StructuredMatrixStyle{UpperHessenberg}()

Broadcast.BroadcastStyle(::StructuredMatrixStyle{SymTridiagonal}, ::StructuredMatrixStyle{Diagonal}) =
    StructuredMatrixStyle{SymTridiagonal}()
Broadcast.BroadcastStyle(::StructuredMatrixStyle{SymTridiagonal}, ::StructuredMatrixStyle{<:Union{Bidiagonal,Tridiagonal}}) =
    StructuredMatrixStyle{Tridiagonal}()
Broadcast.BroadcastStyle(::StructuredMatrixStyle{SymTridiagonal}, ::StructuredMatrixStyle{UpperHessenberg}) =
    StructuredMatrixStyle{UpperHessenberg}()
Broadcast.BroadcastStyle(::StructuredMatrixStyle{SymTridiagonal}, ::StructuredMatrixStyle{Symmetric}) =
    StructuredMatrixStyle{Symmetric}()
Broadcast.BroadcastStyle(::StructuredMatrixStyle{SymTridiagonal}, ::StructuredMatrixStyle{Hermitian}) =
    StructuredMatrixStyle{Hermitian}()

Broadcast.BroadcastStyle(::StructuredMatrixStyle{Tridiagonal}, ::StructuredMatrixStyle{<:Union{Diagonal,Bidiagonal,SymTridiagonal,Tridiagonal}}) =
    StructuredMatrixStyle{Tridiagonal}()
Broadcast.BroadcastStyle(::StructuredMatrixStyle{Tridiagonal}, ::StructuredMatrixStyle{UpperHessenberg}) =
    StructuredMatrixStyle{UpperHessenberg}()

Broadcast.BroadcastStyle(::StructuredMatrixStyle{LowerTriangular}, ::StructuredMatrixStyle{<:Union{Diagonal,LowerTriangular,UnitLowerTriangular}}) =
    StructuredMatrixStyle{LowerTriangular}()
Broadcast.BroadcastStyle(::StructuredMatrixStyle{UpperTriangular}, ::StructuredMatrixStyle{<:Union{Diagonal,UpperTriangular,UnitUpperTriangular}}) =
    StructuredMatrixStyle{UpperTriangular}()
Broadcast.BroadcastStyle(::StructuredMatrixStyle{UpperTriangular}, ::StructuredMatrixStyle{UpperHessenberg}) =
    StructuredMatrixStyle{UpperHessenberg}()
Broadcast.BroadcastStyle(::StructuredMatrixStyle{UnitLowerTriangular}, ::StructuredMatrixStyle{<:Union{Diagonal,LowerTriangular,UnitLowerTriangular}}) =
    StructuredMatrixStyle{LowerTriangular}()
Broadcast.BroadcastStyle(::StructuredMatrixStyle{UnitUpperTriangular}, ::StructuredMatrixStyle{<:Union{Diagonal,UpperTriangular,UnitUpperTriangular}}) =
    StructuredMatrixStyle{UpperTriangular}()
Broadcast.BroadcastStyle(::StructuredMatrixStyle{UnitUpperTriangular}, ::StructuredMatrixStyle{UpperHessenberg}) =
    StructuredMatrixStyle{UpperHessenberg}()

function Broadcast.BroadcastStyle(::StructuredMatrixStyle{UpperHessenberg},
        ::StructuredMatrixStyle{<:Union{Diagonal,Bidiagonal,Tridiagonal,SymTridiagonal,UnitUpperTriangular,UpperTriangular}})
    StructuredMatrixStyle{UpperHessenberg}()
end

Broadcast.BroadcastStyle(::StructuredMatrixStyle{<:Union{LowerTriangular,UnitLowerTriangular}}, ::StructuredMatrixStyle{<:Union{UpperTriangular,UnitUpperTriangular,UpperHessenberg}}) =
    StructuredMatrixStyle{Matrix}()
Broadcast.BroadcastStyle(::StructuredMatrixStyle{<:Union{UpperTriangular,UnitUpperTriangular,UpperHessenberg}}, ::StructuredMatrixStyle{<:Union{LowerTriangular,UnitLowerTriangular}}) =
    StructuredMatrixStyle{Matrix}()

Broadcast.BroadcastStyle(::StructuredMatrixStyle{Symmetric}, ::StructuredMatrixStyle{<:Union{Diagonal,SymTridiagonal}}) =
    StructuredMatrixStyle{Symmetric}()
    Broadcast.BroadcastStyle(::StructuredMatrixStyle{Symmetric}, ::StructuredMatrixStyle{Hermitian}) =
    StructuredMatrixStyle{Hermitian}()

Broadcast.BroadcastStyle(::StructuredMatrixStyle{Hermitian}, ::StructuredMatrixStyle{<:Union{Diagonal,SymTridiagonal,Symmetric}}) =
    StructuredMatrixStyle{Hermitian}()

# Make sure that `StructuredMatrixStyle{Matrix}` doesn't ever end up falling
# through and give back `DefaultArrayStyle{2}`
Broadcast.BroadcastStyle(T::StructuredMatrixStyle{Matrix}, ::StructuredMatrixStyle) = T
Broadcast.BroadcastStyle(::StructuredMatrixStyle, T::StructuredMatrixStyle{Matrix}) = T
Broadcast.BroadcastStyle(T::StructuredMatrixStyle{Matrix}, ::StructuredMatrixStyle{Matrix}) = T

# All other combinations fall back to the default style
Broadcast.BroadcastStyle(::StructuredMatrixStyle, ::StructuredMatrixStyle) = DefaultArrayStyle{2}()

# And a definition akin to similar using the structured type:
structured_broadcast_alloc(bc, ::Type{Diagonal}, ::Type{ElType}, sz::NTuple{2,Integer}) where {ElType} =
    Diagonal(Array{ElType}(undef, sz[1]))
# Bidiagonal is tricky as we need to know if it's upper or lower. The promotion
# system will return Tridiagonal when there's more than one Bidiagonal, but when
# there's only one, we need to make figure out upper or lower
merge_uplos(::Nothing, ::Nothing) = nothing
merge_uplos(a, ::Nothing) = a
merge_uplos(::Nothing, b) = b
merge_uplos(a, b) = a == b ? a : 'T'

find_uplo(a::Union{Bidiagonal, Symmetric, Hermitian}) = a.uplo
find_uplo(a) = nothing
find_uplo(bc::Broadcasted) = mapfoldl(find_uplo, merge_uplos, Broadcast.cat_nested(bc), init=nothing)

function structured_broadcast_alloc(bc, ::Type{Bidiagonal},
        ::Type{ElType}, sz::NTuple{2,Integer}) where {ElType}
    n = sz[1]
    uplo = n > 0 ? find_uplo(bc) : 'U'
    n1 = max(n - 1, 0)
    if count_structedmatrix(Bidiagonal, bc) > 1 && uplo == 'T'
        return Tridiagonal(Array{ElType}(undef, n1), Array{ElType}(undef, n), Array{ElType}(undef, n1))
    end
    return Bidiagonal(Array{ElType}(undef, n),Array{ElType}(undef, n1), uplo)
end
function structured_broadcast_alloc(bc, ::Type{SymTridiagonal},
        ::Type{ElType}, sz::NTuple{2,Integer}) where {ElType}
    n = sz[1]
    SymTridiagonal(Array{ElType}(undef, n),Array{ElType}(undef, max(0,n-1)))
end
function structured_broadcast_alloc(bc, ::Type{Tridiagonal},
        ::Type{ElType}, sz::NTuple{2,Integer}) where {ElType}
    n = sz[1]
    n1 = max(0,n-1)
    Tridiagonal(Array{ElType}(undef, n1),Array{ElType}(undef, n),Array{ElType}(undef, n1))
end
function structured_broadcast_alloc(bc, ::Type{T}, ::Type{ElType},
        sz::NTuple{2,Integer}) where {ElType,T<:Union{UpperOrLowerTriangular, UpperHessenberg}}
    T(Array{ElType}(undef, sz))
end
function structured_broadcast_alloc(bc, ::Type{T}, ::Type{ElType},
        sz::NTuple{2,Integer}) where {ElType, T<:Union{Symmetric,Hermitian}}
    raw_uplo = find_uplo(bc)
    uplo = sym_uplo(raw_uplo == 'T' ? 'U' : raw_uplo)
    T(Array{ElType}(undef, sz), uplo)
end
structured_broadcast_alloc(bc, ::Type{Matrix}, ::Type{ElType}, sz::NTuple{2,Integer}) where {ElType} =
    Array{ElType}(undef, sz)

# A _very_ limited list of structure-preserving functions known at compile-time. This list is
# derived from the formerly-implemented `broadcast` methods in 0.6. Note that this must
# preserve both zeros and ones (for Unit***erTriangular) and symmetry (for SymTridiagonal)
const TypeFuncs = Union{typeof(round),typeof(trunc),typeof(floor),typeof(ceil)}
isstructurepreserving(bc::Broadcasted) = isstructurepreserving(bc.f, bc.args...)
isstructurepreserving(::Union{typeof(abs),typeof(big)}, ::StructuredMatrix) = true
isstructurepreserving(::TypeFuncs, ::StructuredMatrix) = true
isstructurepreserving(::TypeFuncs, ::Ref{<:Type}, ::StructuredMatrix) = true
function isstructurepreserving(::typeof(Base.literal_pow), ::Ref{typeof(^)}, ::StructuredMatrix, ::Ref{Val{N}}) where N
    return N isa Integer && N > 0
end
isstructurepreserving(f, args...) = false

"""
    iszerodefined(T::Type)

Return a `Bool` indicating whether `iszero` is well-defined for objects of type
`T`. By default, this function returns `false` unless `T <: Number`. Note that
this function may return `true` even if `zero(::T)` is not defined as long as
`iszero(::T)` has a method that does not requires `zero(::T)`.

This function is used to determine if mapping the elements of an array with
a specific structure of nonzero elements preserve this structure.
For instance, it is used to determine whether the output of
`tuple.(Diagonal([1, 2]))` is `Diagonal([(1,), (2,)])` or
`[(1,) (0,); (0,) (2,)]`. For this, we need to determine whether `(0,)` is
considered to be zero. `iszero((0,))` falls back to `(0,) == zero((0,))` which
fails as `zero(::Tuple{Int})` is not defined. However,
`iszerodefined(::Tuple{Int})` is `false` hence we fall back to the comparison
`(0,) == 0` which returns `false` and decides that the correct output is
`[(1,) (0,); (0,) (2,)]`.
"""
iszerodefined(::Type) = false
iszerodefined(::Type{<:Number}) = true
iszerodefined(::Type{<:AbstractArray{T}}) where T = iszerodefined(T)
iszerodefined(::Type{<:UniformScaling{T}}) where T = iszerodefined(T)

count_structedmatrix(T, bc::Broadcasted) = sum(Base.Fix2(isa, T), Broadcast.cat_nested(bc); init = 0)

"""
    fzeropreserving(bc) -> Bool

Return true if the broadcasted function call evaluates to zero for structural zeros of the
structured arguments.

For trivial broadcasted values such as `bc::Number`, this reduces to `iszero(bc)`.
"""
function fzeropreserving(bc)
    v = fzero(bc)
    isnothing(v) && return false
    v2 = something(v)
    iszerodefined(typeof(v2)) ? iszero(v2) : isequal(v2, 0)
end

# Any function of symmetric matrices and scalars is symmetric, so we may look into nested broadcasts
function issymmetrypreserving(bc::Broadcasted{StructuredMatrixStyle{T}}) where {T<:Union{Symmetric, SymTridiagonal}}
    return all(x -> x isa Union{Number,Diagonal,Symmetric,SymTridiagonal,UniformScalingMatrix}, Broadcast.cat_nested(bc))
end

ishermitianpreserving(bc::Broadcasted{StructuredMatrixStyle{Hermitian}}) = _ishermitianpreserving(bc)
_ishermitianpreserving(bc::Broadcasted) = bc.f isa HermitianPreservingFunction && all(_ishermitianpreserving, bc.args)
_ishermitianpreserving(x) = x isa Union{Real,Diagonal{<:Real},SymTridiagonal{<:Real},Symmetric{<:Real},Hermitian,UniformScalingMatrix{<:Real}}

const HermitianPreservingFunction = Union{
    typeof(+),typeof(-),typeof(*),typeof(/),
    typeof(abs),typeof(abs2),typeof(real),typeof(conj),
    typeof(exp),typeof(sin),typeof(cos)
}

# Like sparse matrices, we assume that the zero-preservation property of a broadcasted
# expression is stable.  We can test the zero-preservability by applying the function
# in cases where all other arguments are known scalars against a zero from the structured
# matrix. If any non-structured matrix argument is not a known scalar, we give up.
fzero(x::Number) = Some(x)
fzero(::Type{T}) where T = Some(T)
fzero(r::Ref) = Some(r[])
fzero(t::Tuple{Any}) = Some(only(t))
fzero(S::StructuredMatrix) = Some(zero(eltype(S)))
fzero(::StructuredMatrix{<:AbstractMatrix{T}}) where {T<:Number} = Some(haszero(T) ? zero(T)*I : nothing)
# a `UniformScaling` broadcasted with a structured matrix is represented by a `UniformScalingMatrix`
fzero(A::UniformScalingMatrix) = Some(zero(A.λ))
fzero(x) = nothing

# There exist known functions where zeros of structured matrices are preserved under
# broadcasting regardless of other arguments. Some of these require the zeros to be on
# the left and all other arguments entirely nonzero, namely division.
const ZeroAbsorbingFuncs = Union{
    typeof(*), typeof(dot), typeof(&), typeof(lcm)
}
const LeftAbsorbingFuncs = Union{
    typeof(/), typeof(div), typeof(mod), typeof(rem)
}

# For such functions, we add cases not covered above, and fallback otherwise
fzero(::ZeroAbsorbingFuncs, ::AbstractArray{T}) where {T<:Number} = Some(haszero(T) ? zero(T) : nothing)
fzero(::ZeroAbsorbingFuncs, s::StructuredMatrix) = fzero(s)
fzero(::ZeroAbsorbingFuncs, x) = fzero(x)
# Each function in LeftAbsorbingFuncs returns NaN/Inf/error when zero is on the right.
# We check for any zeros and return nothing if true. This falls back to a dense matrix
# as with the scalar case.
fzero(::LeftAbsorbingFuncs, a::AbstractArray{T}) where {T<:Number} = any(iszero, a) ? nothing : Some(one(T))
fzero(::LeftAbsorbingFuncs, s::StructuredMatrix) = fzero(s)
fzero(::LeftAbsorbingFuncs, A::UniformScalingMatrix) = fzero(A)
fzero(::LeftAbsorbingFuncs, x) = fzero(x)

function fzero(bc::Broadcast.Broadcasted{<:Any, <:Any, <:LeftAbsorbingFuncs, <:Tuple{StructuredMatrix, Vararg{Any}}})
    args = map(x -> fzero(bc.f, x), bc.args)
    return any(isnothing, args) ? nothing : Some(bc.f(map(something, args)...))
end

function fzero(bc::Broadcast.Broadcasted{<:Union{Nothing, Broadcast.BroadcastStyle}, <:Any, <:ZeroAbsorbingFuncs})
    args = map(x -> fzero(bc.f, x), bc.args)
    return any(isnothing, args) ? nothing : Some(bc.f(map(something, args)...))
end

function fzero(bc::Broadcast.Broadcasted)
    # Type-assert to prevent inference from widening the result type to AbstractArray.
    # Broadcasted.args is always <: Tuple by construction, but when the Broadcasted type
    # parameter is not fully known (e.g., Broadcasted{StructuredMatrixStyle{T} where T}),
    # inference may widen args, causing any(isnothing, args) to create a cached
    # MethodInstance any(::typeof(isnothing), ::AbstractArray) that is invalidated by
    # any package defining any(f, ::AbstractArraySubtype).
    args = map(fzero, bc.args)::Tuple
    return any(isnothing, args) ? nothing : Some(bc.f(map(something, args)...))
end

function Base.similar(bc::Broadcasted{StructuredMatrixStyle{T}}, ::Type{ElType}) where {T,ElType}
    inds = axes(bc)
    fzerobc = fzeropreserving(bc)
    if isstructurepreserving(bc) || (fzerobc && !(T <: Union{UnitLowerTriangular,UnitUpperTriangular}))
        if T <: SymTridiagonal && !issymmetrypreserving(bc) && !isstructurepreserving(bc)
            return similar(convert(Broadcasted{StructuredMatrixStyle{Tridiagonal}}, bc), ElType)
        end
        return structured_broadcast_alloc(bc, T, ElType, map(length, inds))
    elseif fzerobc && T <: UnitLowerTriangular
        return similar(convert(Broadcasted{StructuredMatrixStyle{LowerTriangular}}, bc), ElType)
    elseif fzerobc && T <: UnitUpperTriangular
        return similar(convert(Broadcasted{StructuredMatrixStyle{UpperTriangular}}, bc), ElType)
    end
    return similar(convert(Broadcasted{DefaultArrayStyle{ndims(bc)}}, bc), ElType)
end

function Base.similar(bc::Broadcasted{StructuredMatrixStyle{T}}, ::Type{ElType}) where {T<:Union{Symmetric,Hermitian},ElType}
    inds = axes(bc)
    if T <: Symmetric && (issymmetrypreserving(bc) || isstructurepreserving(bc))
        return structured_broadcast_alloc(bc, T, ElType, map(length, inds))
    end
    if T <: Hermitian && (ishermitianpreserving(bc) || isstructurepreserving(bc))
        return structured_broadcast_alloc(bc, T, ElType, map(length, inds))
    end
    return similar(convert(Broadcasted{DefaultArrayStyle{ndims(bc)}}, bc), ElType)
end

isvalidstructbc(dest, bc::Broadcasted{T}) where {T<:StructuredMatrixStyle} =
    Broadcast.combine_styles(dest, bc) === Broadcast.combine_styles(dest) &&
    (isstructurepreserving(bc) || fzeropreserving(bc))

isvalidstructbc(dest::Bidiagonal, bc::Broadcasted{StructuredMatrixStyle{Bidiagonal}}) =
    (size(dest, 1) < 2 || find_uplo(bc) == dest.uplo) &&
    (isstructurepreserving(bc) || fzeropreserving(bc))

isvalidstructbc(dest::Symmetric, bc::Broadcasted{StructuredMatrixStyle{T}}) where {T<:Symmetric} =
    Broadcast.combine_styles(dest, bc) === Broadcast.combine_styles(dest) &&
    (isstructurepreserving(bc) || issymmetrypreserving(bc))

isvalidstructbc(dest::Hermitian, bc::Broadcasted{StructuredMatrixStyle{T}}) where {T<:Hermitian} =
    Broadcast.combine_styles(dest, bc) === Broadcast.combine_styles(dest) &&
    (isstructurepreserving(bc) || ishermitianpreserving(bc))

@inline function getindex(bc::Broadcasted, b::BandIndex)
    @boundscheck checkbounds(bc, b)
    @inbounds Broadcast._broadcast_getindex(bc, b)
end

Broadcast.newindex(A, b::BandIndex) = Broadcast.newindex(A, CartesianIndex(b))
function Broadcast.newindex(A::StructuredMatrix, b::BandIndex)
    # we use the fact that a StructuredMatrix is square,
    # and we apply newindex to both the axes at once to obtain the result
    size(A,1) > 1 ? b : BandIndex(0, 1)
end
# All structured matrices are square, and therefore they only broadcast out if they are size (1, 1)
Broadcast.newindex(D::StructuredMatrix, I::CartesianIndex{2}) = size(D) == (1,1) ? CartesianIndex(1,1) : I

# Recursively replace wrapped matrices by their parents to improve broadcasting performance
# We may do this because the indexing within `copyto!` is restricted to the stored indices
preprocess_broadcasted(::Type{T}, A) where {T} = _preprocess_broadcasted(T, A)
function preprocess_broadcasted(::Type{T}, bc::Broadcasted) where {T}
    args = map(x -> preprocess_broadcasted(T, x), bc.args)
    Broadcast.broadcasted(bc.f, args...)
end
# fallback case that doesn't unwrap at all
_preprocess_broadcasted(::Type, x) = x

_preprocess_broadcasted(::Type{Diagonal}, d::Diagonal) = d.diag
_preprocess_broadcasted(::Type{Diagonal}, A::UniformScalingMatrix) = A.λ
# fallback for types that might opt into Diagonal-like structured broadcasting, e.g. wrappers
_preprocess_broadcasted(::Type{Diagonal}, d::AbstractMatrix) = diagview(d)

_preprocess_broadcasted(::Type{LowerTriangular}, A) = lowertridata(A)
_preprocess_broadcasted(::Type{UpperTriangular}, A) = uppertridata(A)
_preprocess_broadcasted(::Type{UpperHessenberg}, A) = upperhessenbergdata(A)

_preprocess_broadcasted(::Type{Symmetric}, A::Symmetric) = parent(A)

function copy(bc::Broadcasted{StructuredMatrixStyle{Diagonal}})
    if isstructurepreserving(bc) || fzeropreserving(bc)
        # forward the broadcasting operation to the diagonal
        bc2 = preprocess_broadcasted(Diagonal, bc)
        return Diagonal(copy(bc2))
    else
        @invoke copy(bc::Broadcasted)
    end
end

# Unalias the broadcast arguments from the destination, as `Broadcast.preprocess` does in the
# generic `copyto!`: the banded methods below write one band after the other, so an argument that
# shares band vectors with `dest` (e.g. `T .= T'` for a `Tridiagonal`) would be read after being
# overwritten. An argument that is `dest` itself is left alone, as elementwise writes are safe.
_unalias_bc(dest, bc::Broadcasted) =
    Broadcasted(bc.style, bc.f, map(arg -> _unalias_bc(dest, arg), bc.args), bc.axes)
_unalias_bc(dest, x) = Broadcast.broadcast_unalias(dest, x)

function copyto!(dest::Diagonal, bc::Broadcasted{<:StructuredMatrixStyle})
    isvalidstructbc(dest, bc) || return copyto!(dest, convert(Broadcasted{Nothing}, bc))
    bc = _unalias_bc(dest, bc)
    axs = axes(dest)
    axes(bc) == axs || Broadcast.throwdm(axes(bc), axs)
    for i in eachindex(dest.diag)
        dest.diag[i] = @inbounds bc[BandIndex(0, i)]
    end
    return dest
end

function copyto!(dest::Bidiagonal, bc::Broadcasted{<:StructuredMatrixStyle})
    isvalidstructbc(dest, bc) || return copyto!(dest, convert(Broadcasted{Nothing}, bc))
    bc = _unalias_bc(dest, bc)
    axs = axes(dest)
    axes(bc) == axs || Broadcast.throwdm(axes(bc), axs)
    for i in eachindex(dest.dv)
        dest.dv[i] = @inbounds bc[BandIndex(0, i)]
    end
    if dest.uplo == 'U'
        for i in eachindex(dest.ev)
            dest.ev[i] = @inbounds bc[BandIndex(1, i)]
        end
    else
        for i in eachindex(dest.ev)
            dest.ev[i] = @inbounds bc[BandIndex(-1, i)]
        end
    end
    return dest
end

function copyto!(dest::SymTridiagonal, bc::Broadcasted{<:StructuredMatrixStyle})
    isvalidstructbc(dest, bc) || return copyto!(dest, convert(Broadcasted{Nothing}, bc))
    bc = _unalias_bc(dest, bc)
    axs = axes(dest)
    axes(bc) == axs || Broadcast.throwdm(axes(bc), axs)
    for i in axs[1]
        dest.dv[i] = @inbounds bc[BandIndex(0, i)]
    end
    for i = 1:size(dest, 1)-1
        v = @inbounds bc[BandIndex(1, i)]
        isequal(v, transpose(@inbounds bc[BandIndex(-1, i)])) ||
            throw(ArgumentError(lazy"broadcasted assignment breaks symmetry between locations ($i, $(i+1)) and ($(i+1), $i)"))
        dest.ev[i] = v
    end
    return dest
end

function copyto!(dest::Tridiagonal, bc::Broadcasted{<:StructuredMatrixStyle})
    isvalidstructbc(dest, bc) || return copyto!(dest, convert(Broadcasted{Nothing}, bc))
    bc = _unalias_bc(dest, bc)
    axs = axes(dest)
    axes(bc) == axs || Broadcast.throwdm(axes(bc), axs)
    for i in eachindex(dest.d)
        dest.d[i] = @inbounds bc[BandIndex(0, i)]
    end
    for i in eachindex(dest.du)
        dest.du[i] = @inbounds bc[BandIndex(1, i)]
    end
    for i in eachindex(dest.dl)
        dest.dl[i] = @inbounds bc[BandIndex(-1, i)]
    end
    return dest
end

function copyto!(dest::LowerTriangular, bc::Broadcasted{<:StructuredMatrixStyle})
    isvalidstructbc(dest, bc) || return copyto!(dest, convert(Broadcasted{Nothing}, bc))
    axs = axes(dest)
    axes(bc) == axs || Broadcast.throwdm(axes(bc), axs)
    bc_unwrapped = preprocess_broadcasted(LowerTriangular, bc)
    for j in axs[2]
        for i in j:axs[1][end]
            @inbounds dest.data[i,j] = bc_unwrapped[CartesianIndex(i, j)]
        end
    end
    return dest
end

function copyto!(dest::UpperTriangular, bc::Broadcasted{<:StructuredMatrixStyle})
    isvalidstructbc(dest, bc) || return copyto!(dest, convert(Broadcasted{Nothing}, bc))
    axs = axes(dest)
    axes(bc) == axs || Broadcast.throwdm(axes(bc), axs)
    bc_unwrapped = preprocess_broadcasted(UpperTriangular, bc)
    for j in axs[2]
        for i in 1:j
            @inbounds dest.data[i,j] = bc_unwrapped[CartesianIndex(i, j)]
        end
    end
    return dest
end

function copyto!(dest::UpperHessenberg, bc::Broadcasted{<:StructuredMatrixStyle})
    isvalidstructbc(dest, bc) || return copyto!(dest, convert(Broadcasted{Nothing}, bc))
    axs = axes(dest)
    axes(bc) == axs || Broadcast.throwdm(axes(bc), axs)
    bc_unwrapped = preprocess_broadcasted(UpperHessenberg, bc)
    for j in axs[2]
        for i in 1:min(size(dest.data,1), j+1)
            @inbounds dest.data[i,j] = bc_unwrapped[CartesianIndex(i, j)]
        end
    end
    return dest
end

# The diagonal of a Symmetric/Hermitian matrix must consist of symmetric/hermitian
# values, which is checked by `setindex!`
@inline function _setindex_symherm!(dest::Union{Symmetric,Hermitian}, v, i, j)
    if i == j
        @inbounds dest[i, j] = v
    else
        @inbounds dest.data[i, j] = v
    end
    return dest
end

function copyto!(dest::Union{Symmetric,Hermitian}, bc::Broadcasted{<:StructuredMatrixStyle})
    isvalidstructbc(dest, bc) || return copyto!(dest, convert(Broadcasted{Nothing}, bc))
    axs = axes(dest)
    axes(bc) == axs || Broadcast.throwdm(axes(bc), axs)
    # the wrapped matrices may only be unwrapped if they store the same triangle as `dest`
    bc_unwrapped = find_uplo(bc) == dest.uplo ? preprocess_broadcasted(Symmetric, bc) : bc
    if dest.uplo == 'U'
        for j in axs[2]
            for i in 1:j
                _setindex_symherm!(dest, @inbounds(bc_unwrapped[CartesianIndex(i, j)]), i, j)
            end
        end
    else
        for j in axs[2]
            for i in j:axs[1][end]
                _setindex_symherm!(dest, @inbounds(bc_unwrapped[CartesianIndex(i, j)]), i, j)
            end
        end
    end
    return dest
end

# Broadcasting into a structured matrix with `UniformScaling` arguments: once the
# `UniformScaling`s have been replaced by (`Diagonal`-like) `UniformScalingMatrix`es,
# treat the broadcast as a structured one, so that only the bands of the destination
# are written (provided that the broadcast preserves its structure, see `isvalidstructbc`).
function Broadcast.materialize!(::UniformScalingStyle, dest::StructuredMatrix, bc::Broadcasted)
    bc′ = Broadcast.instantiate(Broadcasted(bc.style, bc.f, bc.args, axes(dest)))
    return copyto!(dest, _structured_uniformscaling_broadcast(bc′))
end
_structured_uniformscaling_broadcast(bc::Broadcasted{DefaultArrayStyle{2}}) =
    convert(Broadcasted{StructuredMatrixStyle{Diagonal}}, bc)
_structured_uniformscaling_broadcast(bc::Broadcasted) = bc

# We can also implement `map` and its promotion in terms of broadcast with a stricter dimension check
function map(f, A::StructuredMatrix, Bs::StructuredMatrix...)
    sz = size(A)
    for B in Bs
        size(B) == sz || Base.throw_promote_shape_mismatch(sz, size(B))
    end
    return f.(A, Bs...)
end
