# This file is a part of Julia. License is MIT: https://julialang.org/license

# Schur decomposition
"""
    Schur <: Factorization

Matrix factorization type of the Schur factorization of a matrix `A`. This is the
return type of [`schur(_)`](@ref), the corresponding matrix factorization function.

If `F::Schur` is the factorization object, the (quasi) triangular Schur factor can
be obtained via either `F.Schur` or `F.T` and the orthogonal/unitary Schur vectors
via `F.vectors` or `F.Z` such that `A = F.vectors * F.Schur * F.vectors'`. The
eigenvalues of `A` can be obtained with `F.values`.

Iterating the decomposition produces the components `F.T`, `F.Z`, and `F.values`.

# Examples
```jldoctest
julia> A = [5. 7.; -2. -4.]
2×2 Matrix{Float64}:
  5.0   7.0
 -2.0  -4.0

julia> F = schur(A)
Schur{Float64, Matrix{Float64}, Vector{Float64}}
T factor:
2×2 Matrix{Float64}:
 3.0   9.0
 0.0  -2.0
Z factor:
2×2 Matrix{Float64}:
  0.961524  0.274721
 -0.274721  0.961524
eigenvalues:
2-element Vector{Float64}:
  3.0
 -2.0

julia> F.vectors * F.Schur * F.vectors'
2×2 Matrix{Float64}:
  5.0   7.0
 -2.0  -4.0

julia> t, z, vals = F; # destructuring via iteration

julia> t == F.T && z == F.Z && vals == F.values
true
```
"""
struct Schur{Ty,S<:AbstractMatrix,C<:AbstractVector} <: Factorization{Ty}
    T::S
    Z::S
    values::C
    Schur{Ty,S,C}(T::AbstractMatrix{Ty}, Z::AbstractMatrix{Ty},
                  values::AbstractVector) where {Ty,S,C} = new(T, Z, values)
end
Schur(T::AbstractMatrix{Ty}, Z::AbstractMatrix{Ty}, values::AbstractVector) where {Ty} =
    Schur{Ty, typeof(T), typeof(values)}(T, Z, values)
# backwards-compatible constructors (remove with Julia 2.0)
@deprecate(Schur{Ty,S}(T::AbstractMatrix{Ty}, Z::AbstractMatrix{Ty},
                       values::AbstractVector) where {Ty,S},
           Schur{Ty,S,typeof(values)}(T, Z, values))

# iteration for destructuring into components
Base.iterate(S::Schur) = (S.T, Val(:Z))
Base.iterate(S::Schur, ::Val{:Z}) = (S.Z, Val(:values))
Base.iterate(S::Schur, ::Val{:values}) = (S.values, Val(:done))
Base.iterate(S::Schur, ::Val{:done}) = nothing

"""
    schur!(A) -> F::Schur

Same as [`schur`](@ref) but uses the input argument `A` as workspace.

# Examples
```jldoctest
julia> A = [5. 7.; -2. -4.]
2×2 Matrix{Float64}:
  5.0   7.0
 -2.0  -4.0

julia> F = schur!(A)
Schur{Float64, Matrix{Float64}, Vector{Float64}}
T factor:
2×2 Matrix{Float64}:
 3.0   9.0
 0.0  -2.0
Z factor:
2×2 Matrix{Float64}:
  0.961524  0.274721
 -0.274721  0.961524
eigenvalues:
2-element Vector{Float64}:
  3.0
 -2.0

julia> A
2×2 Matrix{Float64}:
 3.0   9.0
 0.0  -2.0
```
"""
schur!(A::StridedMatrix{<:BlasFloat}) = Schur(LinearAlgebra.LAPACK.gees!('V', A)...)

"""
    schur(A) -> F::Schur

Computes the Schur factorization of the matrix `A`. The (quasi) triangular Schur factor can
be obtained from the `Schur` object `F` with either `F.Schur` or `F.T` and the
orthogonal/unitary Schur vectors can be obtained with `F.vectors` or `F.Z` such that
`A = F.vectors * F.Schur * F.vectors'`. The eigenvalues of `A` can be obtained with `F.values`.

For real `A`, the Schur factorization is "quasitriangular", which means that it
is upper-triangular except with 2×2 diagonal blocks for any conjugate pair
of complex eigenvalues; this allows the factorization to be purely real even
when there are complex eigenvalues.  To obtain the (complex) purely upper-triangular
Schur factorization from a real quasitriangular factorization, you can use
`Schur{Complex}(schur(A))`.

Iterating the decomposition produces the components `F.T`, `F.Z`, and `F.values`.

# Examples
```jldoctest
julia> A = [5. 7.; -2. -4.]
2×2 Matrix{Float64}:
  5.0   7.0
 -2.0  -4.0

julia> F = schur(A)
Schur{Float64, Matrix{Float64}, Vector{Float64}}
T factor:
2×2 Matrix{Float64}:
 3.0   9.0
 0.0  -2.0
Z factor:
2×2 Matrix{Float64}:
  0.961524  0.274721
 -0.274721  0.961524
eigenvalues:
2-element Vector{Float64}:
  3.0
 -2.0

julia> F.vectors * F.Schur * F.vectors'
2×2 Matrix{Float64}:
  5.0   7.0
 -2.0  -4.0

julia> t, z, vals = F; # destructuring via iteration

julia> t == F.T && z == F.Z && vals == F.values
true
```
"""
schur(A::AbstractMatrix) = schur!(eigencopy_oftype(A, eigtype(A)))
function schur(A::RealHermSymComplexHerm)
    F = eigen(A; sortby=nothing)
    return Schur(typeof(F.vectors)(Diagonal(F.values)), F.vectors, F.values)
end
function schur(A::Union{UnitUpperTriangular{T},UpperTriangular{T}}) where {T}
    t = eigtype(T)
    Z = copy_similar(A, t)
    return Schur(Z, Matrix{t}(I, size(A)), convert(Vector{t}, diag(A)))
end
function schur(A::Union{UnitLowerTriangular{T},LowerTriangular{T}}) where {T}
    t = eigtype(T)
    # double flip the matrix A
    Z = copy_similar(A, t)
    reverse!(reshape(Z, :))
    # construct "reverse" identity
    n = size(A, 1)
    J = zeros(t, n, n)
    for i in axes(J, 2)
       J[n+1-i, i] = oneunit(t)
    end
    return Schur(Z, J, reverse!(convert(Vector{t}, diag(A))))
end
function schur(A::Bidiagonal{T}) where {T}
    t = eigtype(T)
    if A.uplo == 'U'
        return Schur(Matrix{t}(A), Matrix{t}(I, size(A)), Vector{t}(A.dv))
    else # A.uplo == 'L'
        # construct "reverse" identity
        n = size(A, 1)
        J = zeros(t, n, n)
        for i in axes(J, 2)
            J[n+1-i, i] = oneunit(t)
        end
        dv = reverse!(Vector{t}(A.dv))
        ev = reverse!(Vector{t}(A.ev))
        return Schur(Matrix{t}(Bidiagonal(dv, ev, 'U')), J, dv)
    end
end

function getproperty(F::Schur, d::Symbol)
    if d === :Schur
        return getfield(F, :T)
    elseif d === :vectors
        return getfield(F, :Z)
    else
        getfield(F, d)
    end
end

Base.propertynames(F::Schur) =
    (:Schur, :vectors, fieldnames(typeof(F))...)

function show(io::IO, mime::MIME{Symbol("text/plain")}, F::Schur)
    summary(io, F); println(io)
    println(io, "T factor:")
    show(io, mime, F.T)
    println(io, "\nZ factor:")
    show(io, mime, F.Z)
    println(io, "\neigenvalues:")
    show(io, mime, F.values)
end

# convert a (standard-form) quasi-triangular real Schur factorization into a
# triangular complex Schur factorization.
#
# Based on the "triangularize" function from GenericSchur.jl,
# released under the MIT "Expat" license by @RalphAS
function Schur{CT}(S::Schur{<:Real}) where {CT<:Complex}
    Tr = S.T
    T = CT.(Tr)
    Z = CT.(S.Z)
    n = size(T,1)
    for j=n:-1:2
        if !iszero(Tr[j,j-1])
            # We want a unitary similarity transform from
            # ┌   ┐      ┌     ┐
            # │a b│      │w₁  x│
            # │c a│ into │0  w₂│ where bc < 0 (a,b,c real)
            # └   ┘      └     ┘
            # If we write it as
            # ┌     ┐
            # │u  v'│
            # │-v u'│
            # └     ┘
            # and make the Ansatz that u is real (so v is imaginary),
            # we arrive at a Givens rotation:
            # θ = atan(sqrt(-Tr[j,j-1]/Tr[j-1,j]))
            # s,c = sin(θ), cos(θ)
            s = sqrt(abs(Tr[j,j-1]))
            c = sqrt(abs(Tr[j-1,j]))
            r = hypot(s,c)
            G = Givens(j-1,j,complex(c/r),im*(-s/r))
            lmul!(G,T)
            rmul!(T,G')
            rmul!(Z,G')
        end
    end
    return Schur(triu!(T),Z,diag(T))
end

Schur{Complex}(S::Schur{<:Complex}) = S
Schur{T}(S::Schur{T}) where {T} = S
Schur{T}(S::Schur) where {T} = Schur(T.(S.T), T.(S.Z), T <: Real && !(eltype(S.values) <: Real) ? complex(T).(S.values) : T.(S.values))

"""
    ordschur!(F::Schur, select::AbstractVector{Bool}) -> F::Schur

Same as [`ordschur`](@ref) but overwrites the factorization `F`.
"""
function ordschur!(schur::Schur, select::AbstractVector{Bool})
    _, _, vals = _ordschur!(schur.T, schur.Z, select)
    schur.values[:] = vals
    return schur
end

_ordschur(T::StridedMatrix{Ty}, Z::StridedMatrix{Ty}, select::AbstractVector{Bool}) where {Ty<:BlasFloat} =
    _ordschur!(copy(T), copy(Z), select)

function _ordschur!(T::StridedMatrix{Ty}, Z::StridedMatrix{Ty}, select::AbstractVector{Bool}) where {Ty<:BlasFloat}
    length(select) == size(T, 1) || throw(DimensionMismatch("expected one selection per eigenvalue"))
    return LAPACK.trsen!(collect(BlasInt, select), T, Z)[1:3]
end

"""
    ordschur(F::Schur, select::AbstractVector{Bool}) -> F::Schur

Reorders the Schur factorization `F` of a matrix `A = Z*T*Z'` according to the logical array
`select` returning the reordered factorization `F` object. The selected eigenvalues appear
in the leading diagonal of `F.Schur` and the corresponding leading columns of
`F.vectors` form an orthogonal/unitary basis of the corresponding right invariant
subspace. In the real case, a complex conjugate pair of eigenvalues must be either both
included or both excluded via `select`.
"""
ordschur(schur::Schur, select::AbstractVector{Bool}) =
    Schur(_ordschur(schur.T, schur.Z, select)...)

"""
    ordschur!(S::Schur, p::AbstractVector{<:Integer}) -> S

Reorder the Schur factorization `S` in place so that the eigenvalue at position
`p[i]` moves to position `i`, using adjacent block exchanges [^BD93] [^DK01].
For a real Schur form the two indices of each conjugate pair must appear
consecutively in `p` and in increasing order.

The returned eigenvalues are computed from the reordered Schur form. Roundoff
can split a nearly real pair into two real eigenvalues. Coincident eigenvalues
cannot be reliably distinguished, and an ill-conditioned exchange may fail.

[^BD93]   Zhaojun Bai and James W. Demmel, "On swapping diagonal blocks in real Schur form,"
        Linear Algebra and its Applications Volume 186 pp 75-95, 1993
        https://doi.org/10.1016/0024-3795(93)90286-W

[^DK01]   Daniel Kressner, "Block algorithms for reordering standard and generalized Schur forms,"
        ACM Transactions on Mathematical Software Volume 32 Issue 4 pp 521-532
        https://doi.org/10.1145/1186785.1186787
"""
function ordschur!(S::Schur, p::AbstractVector{<:Integer})
    T = S.T
    Z = S.Z
    vals = S.values

    n = checksquare(T)
    size(Z,1) == n && size(Z,2) == n ||
        throw(ArgumentError("ordschur!: S.Z has incompatible size."))
    length(vals) == n ||
        throw(ArgumentError("ordschur!: S.values has incompatible length."))
    length(p) == n ||
        throw(ArgumentError("ordschur!: permutation p must have length equal to size(S.T,1)."))

    # dest[i] is the requested position of the entry currently at i. Validate
    # the entire permutation before changing either factor.
    dest = zeros(Int, n)
    for (k, i) in enumerate(p)
        1 <= i <= n && iszero(dest[Int(i)]) ||
            throw(ArgumentError("ordschur!: permutation p must contain each index 1:n exactly once."))
        dest[Int(i)] = k
    end
    if eltype(T) <: Real
        for i in 1:n-1
            if !iszero(T[i+1,i]) && dest[i+1] != dest[i] + 1
                throw(ArgumentError("ordschur!: indices $i and $(i+1) belong to the same 2x2 real Schur block. They must remain adjacent in p and in increasing order."))
            end
        end
    end

    work = _schur_swap_workspace(eltype(T))
    tol = sqrt(eps(real(float(oneunit(eltype(T))))))
    pos = 1
    while pos <= n
        j = findnext(==(pos), dest, pos)::Int
        # A swap may split either real pair. Read both block boundaries
        # from T each time. If the moving pair splits, its second entry
        # will be moved independently on the next outer iteration.
        while j > pos
            i = j > pos+1 && !iszero(T[j-1,j-2]) ? j-2 : j-1
            last = j < n && !iszero(T[j+1,j]) ? j+1 : j
            λ = _schur_block_value(T, i, j-1)
            μ = _schur_block_value(T, j, last)
            abs(λ - μ) <= tol * max(opnorm(view(T, i:last, i:last), 1), 1) &&
                @warn "ordschur!: blocks $(i:last) have coinciding eigenvalues, so the requested order holds only up to their spectral gap."

            _swap_adj_schur_blocks!(T, Z, i, j, last, work)

            # Rotate the destination indices by the pre-swap block sizes.
            s = last - j + 1
            for k in j-1:-1:i
                dest[k+s] = dest[k]
            end
            dest[i] = pos
            s == 2 && (dest[i+1] = pos+1)
            j = i
        end

        # The leading block is now final. Its computed eigenvalues may
        # differ from the input values, especially after a split.
        if pos < n && !iszero(T[pos+1,pos])
            vals[pos] = _schur_block_value(T, pos, pos+1)
            vals[pos+1] = conj(vals[pos])
            pos += 2
        else
            vals[pos] = T[pos,pos]
            pos += 1
        end
    end
    return S
end

# For two conjugate pairs the closest eigenvalues are on the same side
# of the real axis. Take square roots separately to avoid overflow.
@inline function _schur_block_value(T, i, j)
    i == j && return T[i,i]
    return complex(T[i,i], sqrt(abs(T[i,j])) * sqrt(abs(T[j,i])))
end

_schur_swap_workspace(::Type{<:BlasFloat}) = nothing
_schur_swap_workspace(::Type{T}) where {T} =
    (Matrix{T}(I, 2, 2), Matrix{T}(undef, 4, 4), Matrix{T}(undef, 4, 4),
     Vector{T}(undef, 4), Matrix{T}(undef, 4, 2))

function _swap_adj_schur_blocks!(T::StridedMatrix{<:BlasFloat}, Z::StridedMatrix, i, j, last, ::Nothing)
    LAPACK.trexc!(BlasInt(j), BlasInt(i), T, Z)
end

function _schur_rotate!(T, Z, G)
    lmul!(G, T)
    rmul!(T, G')
    rmul!(Z, G')
end

# Restore standard real Schur form by equalizing the diagonal entries.
function _standardize_schur_block!(T, Z, i)
    j = i + 1
    a, b, c, d = T[i,i], T[i,j], T[j,i], T[j,j]
    if a != d
        # tan(2θ) = -(a-d)/(b+c). Choose |θ| <= π/4.
        δ, σ = a-d, b+c
        scale = max(abs(δ), abs(σ))
        δ, σ = δ/scale, σ/scale
        t = -δ / (σ + copysign(hypot(σ, δ), σ))
        cs = inv(hypot(one(t), t))
        _schur_rotate!(T, Z, Givens(i, j, cs, t*cs))
        T[i,i] = T[j,j] = a/2 + d/2
    end
    b, c = T[i,j], T[j,i]
    if !iszero(c) && (iszero(b) || signbit(b) == signbit(c))
        # Roundoff has produced real roots. Align the first column
        # with a real eigenvector and deflate the pair.
        G, _ = givens(sqrt(abs(b)), sqrt(abs(c)), i, j)
        _schur_rotate!(T, Z, G)
        T[j,i] = zero(eltype(T))
    end
end

@views function _swap_adj_schur_blocks!(T::StridedMatrix, Z::StridedMatrix, i, j, last, work)
    if j == i+1 && last == j
        # [T[i,j], T[j,j] - T[i,i]] is an eigenvector for T[j,j].
        # This also handles equal eigenvalues without a singular solve.
        a, d = T[i,i], T[j,j]
        G, _ = givens(T[i,j], d-a, i, j)
        _schur_rotate!(T, Z, G)
        T[i,i] = d
        T[j,j] = a
        T[j,i] = zero(eltype(T))
        return
    end

    Δ, M_K0, M_K1, M_rhs, M_Q = work
    s1, s2 = j-i, last-j+1
    m, r = s1+s2, s1*s2
    K = M_K0[1:r,1:r]
    rhs = M_rhs[1:r]
    Q = M_Q[1:m,1:s2]
    block = T[i:last,i:last]

    # Solve A*X - X*B = -C. Bound small pivots in the column-pivoted
    # QR factorization so coincident spectra do not cause a zero divide.
    kron!(K, Δ[1:s2,1:s2], T[i:j-1,i:j-1])
    K .-= kron!(M_K1[1:r,1:r], transpose(T[j:last,j:last]), Δ[1:s1,1:s1])
    rhs .= .-vec(T[i:j-1,j:last])
    ε = eps(one(eltype(T)))
    smin = max(floatmin(eltype(T))/ε, ε * maximum(abs, block))
    F = qr!(K, ColumnNorm())
    for k in 1:r
        abs(K[k,k]) < smin && (K[k,k] = copysign(smin, K[k,k]))
    end
    ldiv!(F, rhs)

    # The first s2 columns of the orthogonal factor span [X; I].
    Q[1:s1,1:s2] .= reshape(rhs, s1, s2)
    Q[s1+1:m,1:s2] .= Δ[1:s2,1:s2]
    U = qr!(Q).Q

    # Check the local similarity before dropping the lower-left block.
    trial = M_K1[1:m,1:m]
    copyto!(trial, block)
    lmul!(U', trial)
    rmul!(trial, U)
    maximum(abs, trial[s2+1:m,1:s2]) <= 32smin ||
        error("ordschur!: adjacent Schur blocks are too ill-conditioned to swap.")
    trial[s2+1:m,1:s2] .= zero(eltype(T))
    copyto!(block, trial)
    lmul!(U', T[i:last,last+1:end])
    rmul!(T[1:i-1,i:last], U)
    rmul!(Z[:,i:last], U)

    s2 == 2 && _standardize_schur_block!(T, Z, i)
    s1 == 2 && _standardize_schur_block!(T, Z, i+s2)
    return
end

"""
    GeneralizedSchur <: Factorization

Matrix factorization type of the generalized Schur factorization of two matrices
`A` and `B`. This is the return type of [`schur(_, _)`](@ref), the corresponding
matrix factorization function.

If `F::GeneralizedSchur` is the factorization object, the (quasi) triangular Schur
factors can be obtained via `F.S` and `F.T`, the left unitary/orthogonal Schur
vectors via `F.left` or `F.Q`, and the right unitary/orthogonal Schur vectors can
be obtained with `F.right` or `F.Z` such that `A=F.left*F.S*F.right'` and
`B=F.left*F.T*F.right'`. The generalized eigenvalues of `A` and `B` can be obtained
with `F.α./F.β`.

Iterating the decomposition produces the components `F.S`, `F.T`, `F.Q`, `F.Z`,
`F.α`, and `F.β`.
"""
struct GeneralizedSchur{Ty,M<:AbstractMatrix,A<:AbstractVector,B<:AbstractVector{Ty}} <: Factorization{Ty}
    S::M
    T::M
    α::A
    β::B
    Q::M
    Z::M
    function GeneralizedSchur{Ty,M,A,B}(S::AbstractMatrix{Ty}, T::AbstractMatrix{Ty},
                                        alpha::AbstractVector, beta::AbstractVector{Ty},
                                        Q::AbstractMatrix{Ty}, Z::AbstractMatrix{Ty}) where {Ty,M,A,B}
        new{Ty,M,A,B}(S, T, alpha, beta, Q, Z)
    end
end
function GeneralizedSchur(S::AbstractMatrix{Ty}, T::AbstractMatrix{Ty},
                          alpha::AbstractVector, beta::AbstractVector{Ty},
                          Q::AbstractMatrix{Ty}, Z::AbstractMatrix{Ty}) where Ty
    GeneralizedSchur{Ty, typeof(S), typeof(alpha), typeof(beta)}(S, T, alpha, beta, Q, Z)
end
# backwards-compatible constructors (remove with Julia 2.0)
@deprecate(GeneralizedSchur{Ty,M}(S::AbstractMatrix{Ty}, T::AbstractMatrix{Ty},
                                 alpha::AbstractVector, beta::AbstractVector{Ty},
                                 Q::AbstractMatrix{Ty}, Z::AbstractMatrix{Ty}) where {Ty,M},
           GeneralizedSchur{Ty,M,typeof(alpha),typeof(beta)}(S, T, alpha, beta, Q, Z))

# iteration for destructuring into components
Base.iterate(S::GeneralizedSchur) = (S.S, Val(:T))
Base.iterate(S::GeneralizedSchur, ::Val{:T}) = (S.T, Val(:Q))
Base.iterate(S::GeneralizedSchur, ::Val{:Q}) = (S.Q, Val(:Z))
Base.iterate(S::GeneralizedSchur, ::Val{:Z}) = (S.Z, Val(:α))
Base.iterate(S::GeneralizedSchur, ::Val{:α}) = (S.α, Val(:β))
Base.iterate(S::GeneralizedSchur, ::Val{:β}) = (S.β, Val(:done))
Base.iterate(S::GeneralizedSchur, ::Val{:done}) = nothing

"""
    schur!(A::StridedMatrix, B::StridedMatrix) -> F::GeneralizedSchur

Same as [`schur`](@ref) but uses the input matrices `A` and `B` as workspace.
"""
function schur!(A::StridedMatrix{T}, B::StridedMatrix{T}) where {T<:BlasFloat}
    if LAPACK.version() < v"3.6.0"
        GeneralizedSchur(LinearAlgebra.LAPACK.gges!('V', 'V', A, B)...)
    else
        GeneralizedSchur(LinearAlgebra.LAPACK.gges3!('V', 'V', A, B)...)
    end
end

"""
    schur(A, B) -> F::GeneralizedSchur

Computes the Generalized Schur (or QZ) factorization of the matrices `A` and `B`. The
(quasi) triangular Schur factors can be obtained from the `Schur` object `F` with `F.S`
and `F.T`, the left unitary/orthogonal Schur vectors can be obtained with `F.left` or
`F.Q` and the right unitary/orthogonal Schur vectors can be obtained with `F.right` or
`F.Z` such that `A=F.left*F.S*F.right'` and `B=F.left*F.T*F.right'`. The
generalized eigenvalues of `A` and `B` can be obtained with `F.α./F.β`.

Iterating the decomposition produces the components `F.S`, `F.T`, `F.Q`, `F.Z`,
`F.α`, and `F.β`.
"""
function schur(A::AbstractMatrix, B::AbstractMatrix)
    S = promote_type(eigtype(A), _valeltype(B))
    return schur!(copy_similar(A, S), copy_similar(B, S))
end

"""
    ordschur!(F::GeneralizedSchur, select::Union{Vector{Bool},BitVector}) -> F::GeneralizedSchur

Same as `ordschur` but overwrites the factorization `F`.
"""
function ordschur!(gschur::GeneralizedSchur, select::Union{Vector{Bool},BitVector})
    _, _, α, β, _, _ = _ordschur!(gschur.S, gschur.T, gschur.Q, gschur.Z, select)
    gschur.α[:] = α
    gschur.β[:] = β
    return gschur
end

_ordschur(S::StridedMatrix{Ty}, T::StridedMatrix{Ty}, Q::StridedMatrix{Ty},
    Z::StridedMatrix{Ty}, select::Union{Vector{Bool},BitVector}) where {Ty<:BlasFloat} =
        _ordschur!(copy(S), copy(T), copy(Q), copy(Z), select)

_ordschur!(S::StridedMatrix{Ty}, T::StridedMatrix{Ty}, Q::StridedMatrix{Ty},
    Z::StridedMatrix{Ty}, select::Union{Vector{Bool},BitVector}) where {Ty<:BlasFloat} =
        LinearAlgebra.LAPACK.tgsen!(convert(Vector{BlasInt}, select), S, T, Q, Z)

"""
    ordschur(F::GeneralizedSchur, select::Union{Vector{Bool},BitVector}) -> F::GeneralizedSchur

Reorders the Generalized Schur factorization `F` of a matrix pair `(A, B) = (Q*S*Z', Q*T*Z')`
according to the logical array `select` and returns a GeneralizedSchur object `F`. The
selected eigenvalues appear in the leading diagonal of both `F.S` and `F.T`, and the
left and right orthogonal/unitary Schur vectors are also reordered such that
`(A, B) = F.Q*(F.S, F.T)*F.Z'` still holds and the generalized eigenvalues of `A`
and `B` can still be obtained with `F.α./F.β`.
"""
ordschur(gschur::GeneralizedSchur, select::Union{Vector{Bool},BitVector}) =
    GeneralizedSchur(_ordschur(gschur.S, gschur.T, gschur.Q, gschur.Z, select)...)

function getproperty(F::GeneralizedSchur, d::Symbol)
    if d === :values
        return getfield(F, :α) ./ getfield(F, :β)
    elseif d === :alpha
        return getfield(F, :α)
    elseif d === :beta
        return getfield(F, :β)
    elseif d === :left
        return getfield(F, :Q)
    elseif d === :right
        return getfield(F, :Z)
    else
        getfield(F, d)
    end
end

Base.propertynames(F::GeneralizedSchur) =
    (:values, :left, :right, fieldnames(typeof(F))...)

function show(io::IO, mime::MIME{Symbol("text/plain")}, F::GeneralizedSchur)
    summary(io, F); println(io)
    println(io, "S factor:")
    show(io, mime, F.S)
    println(io, "\nT factor:")
    show(io, mime, F.T)
    println(io, "\nQ factor:")
    show(io, mime, F.Q)
    println(io, "\nZ factor:")
    show(io, mime, F.Z)
    println(io, "\nα:")
    show(io, mime, F.α)
    println(io, "\nβ:")
    show(io, mime, F.β)
end

# Conversion
AbstractMatrix(F::Schur) = (F.Z * F.T) * F.Z'
AbstractArray(F::Schur) = AbstractMatrix(F)
Matrix(F::Schur) = Array(AbstractArray(F))
Array(F::Schur) = Matrix(F)

copy(F::Schur) = Schur(copy(F.T), copy(F.Z), copy(F.values))
copy(F::GeneralizedSchur) = GeneralizedSchur(copy(F.S), copy(F.T), copy(F.α), copy(F.β), copy(F.Q), copy(F.Z))
