# This file is a part of Julia. License is MIT: https://julialang.org/license

module TestAbstractQ

isdefined(Main, :pruned_old_LA) || @eval Main include("prune_old_LA.jl")

using Test
using LinearAlgebra
using LinearAlgebra: AbstractQ, AdjointQ
import LinearAlgebra: lmul!, rmul!
import Base: size, convert

const TESTDIR = joinpath(dirname(pathof(LinearAlgebra)), "..", "test")
const TESTHELPERS = joinpath(TESTDIR, "testhelpers", "testhelpers.jl")
isdefined(Main, :LinearAlgebraTestHelpers) || Base.include(Main, TESTHELPERS)
using Main.LinearAlgebraTestHelpers: COMPREHENSIVE

n = 5

@testset "custom AbstractQ type" begin
    struct MyQ{T,S<:AbstractQ{T}} <: AbstractQ{T}
        Q::S
    end
    MyQ{T}(Q::AbstractQ) where {T} = (P = convert(AbstractQ{T}, Q); MyQ{T,typeof(P)}(P))
    MyQ(Q::MyQ) = Q

    Base.size(Q::MyQ) = size(Q.Q)
    LinearAlgebra.lmul!(Q::MyQ, B::AbstractVecOrMat) = lmul!(Q.Q, B)
    LinearAlgebra.lmul!(adjQ::AdjointQ{<:Any,<:MyQ}, B::AbstractVecOrMat) = lmul!(parent(adjQ).Q', B)
    LinearAlgebra.rmul!(A::AbstractVecOrMat, Q::MyQ) = rmul!(A, Q.Q)
    LinearAlgebra.rmul!(A::AbstractVecOrMat, adjQ::AdjointQ{<:Any,<:MyQ}) = rmul!(A, parent(adjQ).Q')
    Base.convert(::Type{AbstractQ{T}}, Q::MyQ) where {T} = MyQ{T}(Q.Q)
    LinearAlgebra.det(Q::MyQ) = det(Q.Q)

    for T in (Float64, ComplexF64)
        A = rand(T, n, n)
        F = qr(A)
        Q = MyQ(F.Q)
        @test ndims(Q) == 2
        @test eltype([A, Q]) == Union{AbstractQ{T}, AbstractMatrix{T}} # promotion
        T <: Real && @test transpose(Q) == adjoint(Q)
        T <: Complex && @test_throws ErrorException transpose(Q)
        @test convert(AbstractQ{complex(T)}, Q) isa MyQ{complex(T)}
        @test convert(AbstractQ{complex(T)}, Q') isa AdjointQ{<:complex(T),<:MyQ{complex(T)}}
        @test Q == Matrix(Q) == Q
        @test Q ≈ Matrix(Q) ≈ Q
        @test *(Q) == Q
        @test Q*I ≈ Q.Q*I rtol=2eps(real(T))
        @test Q'*I ≈ Q.Q'*I rtol=2eps(real(T))
        @test I*Q ≈ Q.Q*I rtol=2eps(real(T))
        @test I*Q' ≈ I*Q.Q' rtol=2eps(real(T))
        @test Q^3 ≈ Q*Q*Q
        @test Q^2 ≈ Q*Q
        @test Q^1 == Q
        @test Q^(-1) == Q'
        @test (Q')^(-1) == Q
        @test (Q')^2 ≈ Q'*Q'
        @test abs(det(Q)) ≈ 1
        @test logabsdet(Q)[1] ≈ 0 atol=2n*eps(real(T))
        @test logdet(Q) ≈ log(sign(det(Q)))
        y = rand(T, n)
        @test Q * y ≈ Q.Q * y ≈ Q' \ y ≈ ldiv!(Q', copy(y)) ≈ ldiv!(zero(y), Q', y)
        @test Q'y ≈ Q.Q' * y ≈ Q \ y ≈ ldiv!(Q, copy(y)) ≈ ldiv!(zero(y), Q, y)
        @test y'Q ≈ y'Q.Q ≈ y' / Q'
        @test y'Q' ≈ y'Q.Q' ≈ y' / Q
        y = Matrix(y')
        @test y*Q ≈ y*Q.Q ≈ y / Q' ≈ rdiv!(copy(y), Q')
        @test y*Q' ≈ y*Q.Q' ≈ y / Q ≈ rdiv!(copy(y), Q)
        Y = rand(T, n, n); X = similar(Y)
        for transQ in (identity, adjoint), transY in (identity, adjoint), Y in (Y, Y')
            @test mul!(X, transQ(Q), transY(Y)) ≈ transQ(Q) * transY(Y) ≈ transQ(Q.Q) * transY(Y)
            @test mul!(X, transY(Y), transQ(Q)) ≈ transY(Y) * transQ(Q) ≈ transY(Y) * transQ(Q.Q)
        end
        @test Matrix(Q) ≈ Q[:,:] ≈ copyto!(zeros(T, size(Q)), Q) ≈ Q.Q*I
        @test Matrix(Q') ≈ (Q')[:,:] ≈ copyto!(zeros(T, size(Q)), Q') ≈ Q.Q'*I
        @test_deprecated convert(Matrix, Q)
        @test_deprecated convert(Matrix, Q')
        @test AbstractMatrix(Q) ≈ AbstractArray(Q) ≈ AbstractMatrix{T}(Q) ≈ AbstractArray{T}(Q)
        @test Q[1,:] == Q.Q[1,:] == view(Q, 1, :)
        @test Q[:,1] == Q.Q[:,1] == view(Q, :, 1)
        @test Q[1,1] == Q.Q[1,1]
        @test Q[:] == Q.Q[:]
        @test Q[:,1:3] == Q.Q[:,1:3] == view(Q, :, 1:3)
        @test Q[:,1:3] ≈ Matrix(Q)[:,1:3]
        @test Q[2:3,2:3] == view(Q, 2:3, 2:3) ≈ Matrix(Q)[2:3,2:3]
        @test_throws BoundsError Q[0,1]
        @test_throws BoundsError Q[n+1,1]
        @test_throws BoundsError Q[1,0]
        @test_throws BoundsError Q[1,n+1]
        @test_throws BoundsError Q[:,1:n+1]
        @test_throws BoundsError Q[:,0:n]
        for perm in ((1, 2), (2, 1))
            P = PermutedDimsArray(zeros(T, size(Q)), perm)
            @test copyto!(P, Q) ≈ Matrix(Q)
        end
        x = randn(T)
        @test x * Q ≈ (x*I)*Q ≈ x * Q.Q
        @test Q * x ≈ Q*(x*I) ≈ Q.Q * x
        @test x * Q' ≈ (x*I)* Q' ≈ x * Q.Q'
        @test Q' * x ≈ Q'*(x*I) ≈ Q.Q' * x
        x = rand(T, 1)
        Q = MyQ(qr(rand(T, 1, 1)).Q)
        @test x * Q ≈ x * Q.Q
        @test x * Q' ≈ x * Q.Q'
        @test Q * x ≈ Q.Q * x
        @test Q' * x ≈ Q.Q' * x
    end
    A = randn(Float64, 5, 3)
    F = qr(A)
    Q = MyQ(F.Q)
    Prect = Matrix(F.Q)
    Psquare = collect(F.Q)
    @test Q == Prect
    @test Q == Psquare
    @test Q == F.Q*I
    @test Q ≈ Prect
    @test Q ≈ Psquare
    @test Q ≈ F.Q*I

    @testset "similar" begin
        QS = similar(Q)
        @test QS isa Matrix{eltype(Q)}
        @test size(QS) == size(Q)

        QS = similar(Q, Int8)
        @test QS isa Matrix{Int8}
        @test size(QS) == size(Q)

        QS = similar(Q, 1)
        @test QS isa Vector{eltype(Q)}
        @test size(QS) == (1,)

        QS = similar(Q, Int8, 2)
        @test QS isa Vector{Int8}
        @test size(QS) == (2,)

        QS = similar(Q, Int8, ())
        @test QS isa Array{Int8,0}

        QS = similar(Q, ())
        @test QS isa Array{eltype(Q),0}
    end

    # matrix division
    q, r = F
    R = randn(Float64, 5, 5)
    @test q / r ≈ Matrix(q) / r
    @test_throws DimensionMismatch MyQ(q) / r # doesn't have size flexibility
    @test q / R ≈ collect(q) / R
    @test copy(r') \ q' ≈ (q / r)'
    @test_throws DimensionMismatch copy(r') \ MyQ(q')
    @test r \ q' ≈ r \ Matrix(q)'
    @test R \ q' ≈ R \ MyQ(q') ≈ R \ collect(q')
    @test R \ q ≈ R \ MyQ(q) ≈ R \ collect(q)
    B = copy(A')
    G = lq(B)
    l, q = G
    L = R
    @test l \ q ≈ l \ Matrix(q)
    @test_throws DimensionMismatch l \ MyQ(q)
    @test L \ q ≈ L \ collect(q)
    @test q' / copy(l') ≈ (l \ q)'
    @test_throws DimensionMismatch MyQ(q') / copy(l')
    @test q' / l ≈ Matrix(q)' / l
    @test q' / L ≈ MyQ(q') / L ≈ collect(q)' / L
    @test q / L ≈ Matrix(q) / L
    @test MyQ(q) / L ≈ collect(q) / L
end

@testset "arrays that are overwritten must not share memory with Q" begin
    # each returns (Q, storage of Q)
    factorizations = (
        T -> (F = qr(rand(T, n, n)); (F.Q, F.factors)),              # QRCompactWYQ
        T -> (F = qr(rand(T, n, n), ColumnNorm()); (F.Q, F.factors)), # QRPackedQ
        T -> (F = hessenberg(rand(T, n, n)); (F.Q, F.factors)),
        # only the uplo triangle of the factors of a Hermitian Hessenberg factorization is
        # written; zero the other one, which Q doesn't read, so that the factors are defined
        T -> (A = rand(T, n, n); F = hessenberg(Hermitian(A + A' + tril(A, -1)));
              F.uplo == 'U' ? triu!(F.factors) : tril!(F.factors); (F.Q, F.factors)),
        T -> (F = lq(rand(T, n, n)); (F.Q, F.factors)),
    )
    overwriting = (
        (Q, S) -> mul!(S, Q, rand(eltype(S), n, n)),
        (Q, S) -> mul!(S, rand(eltype(S), n, n), Q),
        (Q, S) -> mul!(view(S, :, 1), Q, rand(eltype(S), n)),
        (Q, S) -> mul!(S, Q, Q),
        (Q, S) -> copyto!(S, Q),
        (Q, S) -> lmul!(Q, S),
        (Q, S) -> rmul!(S, Q),
        (Q, S) -> ldiv!(Q, S),
        (Q, S) -> rdiv!(S, Q),
        (Q, S) -> lmul!(Q, view(S, :, :)'),
    )
    @testset for T in (Float64, (@static COMPREHENSIVE ? (ComplexF64,) : ())...), mk in factorizations, adj in (false, true)
        for op in overwriting
            Q, S = mk(T); Q = adj ? Q' : Q
            S0 = copy(S)
            @test_throws ArgumentError op(Q, S)
            @test S == S0 # the check comes before anything is written
        end
        # the output may be the other factor, as that is copied into the output first
        Q, S = mk(T); Q = adj ? Q' : Q
        Qm = Matrix(Q)
        B = rand(T, n, n); B0 = copy(B)
        @test mul!(B, Q, B) ≈ Qm * B0
        B = rand(T, n, n); B0 = copy(B)
        @test mul!(B, B, Q) ≈ B0 * Qm
        V = rand(T, n, n+1); B0 = V[:, 1:n]
        @test mul!(view(V, :, 2:n+1), Q, view(V, :, 1:n)) ≈ Qm * B0
        @test mul!(similar(S), Q, S) ≈ Qm * S
    end
    # generic (non-BLAS) kernels
    for Q in (qr(big.(rand(n, n))).Q, lq(big.(rand(n, n))).Q)
        S = Q.factors
        S0 = copy(S)
        @test_throws ArgumentError lmul!(Q, S)
        @test_throws ArgumentError rmul!(S, Q')
        @test_throws ArgumentError mul!(S, Q, big.(rand(n, n)))
        @test S == S0
    end
    # the LAPACK wrappers check this themselves
    A = rand(n, n); τ = LAPACK.geqrf!(A)[2]
    @test_throws ArgumentError LAPACK.ormqr!('L', 'N', A, τ, A)
    @test_throws ArgumentError LAPACK.ormqr!('L', 'N', A, τ, view(A, :, 1:2))
    # empty fields don't count as shared memory (all empty arrays may share an address)
    Q1 = hessenberg(rand(1, 1)).Q # empty τ
    @test isempty(Q1.τ) && !LinearAlgebra.deepmightalias(Bidiagonal([1.0], Float64[], :U), Q1)
    # factorizations of views: only overlapping views of the same parent count as shared memory
    for T in (Float64, BigFloat)
        M = rand(T, 6, 5)
        Q = (T === Float64 ? qr!(view(M, :, 1:3)) : qr!(view(M, :, 1:3), NoPivot())).Q
        Qm = Q * I; M0 = copy(M) # the square Q
        @test lmul!(Q, view(M, :, 4:5)) ≈ Qm * M0[:, 4:5]
        B = rand(T, 6, 2)
        @test mul!(view(M, :, 4:5), Q, B) ≈ Qm * B
        @test_throws ArgumentError lmul!(Q, view(M, :, 3:4))
        @test_throws ArgumentError mul!(view(M, :, 3:4), Q, B)
    end
end

@testset "REPL display" begin
    # a Q is displayed like its matrix representation, with the entries computed columnwise
    body(str) = split(str, '\n')[2:end]
    for Q in (qr(rand(4, 3)).Q, qr(rand(4, 3), ColumnNorm()).Q, hessenberg(rand(4, 4)).Q,
              lq(rand(3, 4)).Q, qr(rand(ComplexF64, 4, 4)).Q), P in (Q, Q')
        str = sprint(show, "text/plain", P)
        @test startswith(str, summary(P) * ":\n")
        @test body(str) == body(sprint(show, "text/plain", P*I))
    end
    @test sprint(show, "text/plain", qr(zeros(0, 0)).Q) == summary(qr(zeros(0, 0)).Q)
    # a large Q is displayed truncated, and only the displayed columns get computed
    Q = qr(rand(100, 100)).Q
    ctx = (:limit => true, :displaysize => (24, 80))
    for P in (Q, Q')
        str = sprint(show, "text/plain", P; context=ctx)
        @test occursin("⋮", str) && occursin("…", str)
        @test body(str) == body(sprint(show, "text/plain", P*I; context=ctx))
        C = LinearAlgebra.QDisplayCache(P)
        show(IOContext(devnull, ctx...), "text/plain", C)
        @test 0 < length(C.columns) < 20
        @test all(j -> C.columns[j] == P[:, j], keys(C.columns))
    end
end

@testset "multiplication with abstract element types" begin
    # the result keeps the promoted abstract element type, as for the dense Q
    U = [4.0 1 0; 1 3 1; 0 1 2]
    Q = qr(U).Q
    MQ = Matrix(Q)
    bn = Number[1, 2.0, 3]
    Br = Real[1 2; 3 4.0; 5 6]
    for (A, B, MA, MB, T) in ((Q, bn, MQ, bn, Number), (Q, Br, MQ, Br, Real), (Br', Q, Br', MQ, Real),
                              (Q', bn, MQ', bn, Number), (lq(U), bn, U, bn, Number))
        @test eltype(A * B) === T
        @test A * B ≈ MA * MB
    end
end

end # module
