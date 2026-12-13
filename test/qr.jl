# This file is a part of Julia. License is MIT: https://julialang.org/license

module TestQR

isdefined(Main, :pruned_old_LA) || @eval Main include("prune_old_LA.jl")

using Test, LinearAlgebra, Random
using LinearAlgebra: BlasComplex, BlasFloat, BlasReal, QRPivoted, QRCompactWY, rmul!, lmul!
using LinearAlgebra: QRCompactWYQ, QRPackedQ, _lqmul!, _rqmul!

const TESTDIR = joinpath(dirname(pathof(LinearAlgebra)), "..", "test")
const TESTHELPERS = joinpath(TESTDIR, "testhelpers", "testhelpers.jl")
isdefined(Main, :LinearAlgebraTestHelpers) || Base.include(Main, TESTHELPERS)
using Main.LinearAlgebraTestHelpers.Quaternions
using Main.LinearAlgebraTestHelpers.Furlongs
using Main.LinearAlgebraTestHelpers.SizedArrays
using Main.LinearAlgebraTestHelpers: COMPREHENSIVE

n = 10

# Split n into 2 parts for tests needing two matrices
n1 = div(n, 2)
n2 = 2*n1

Random.seed!(1234325)

areal = randn(n,n)/2
aimg  = randn(n,n)/2
a2real = randn(n,n)/2
a2img  = randn(n,n)/2
breal = randn(n,2)/2
bimg  = randn(n,2)/2

# helper functions to unambiguously recover explicit forms of an implicit QR Q
squareQ(Q::LinearAlgebra.AbstractQ) = Q*I
rectangularQ(Q::LinearAlgebra.AbstractQ) = Matrix(Q)

@testset for eltya in (Float64, ComplexF64, BigFloat, Int, (@static COMPREHENSIVE ? (Float32, ComplexF32) : ())...)
    raw_a = eltya == Int ? rand(1:7, n, n) : convert(Matrix{eltya}, eltya <: Complex ? complex.(areal, aimg) : areal)
    raw_a2 = eltya == Int ? rand(1:7, n, n) : convert(Matrix{eltya}, eltya <: Complex ? complex.(a2real, a2img) : a2real)
    asym = raw_a' + raw_a                  # symmetric indefinite
    apd  = raw_a' * raw_a                 # symmetric positive-definite
    ε = εa = eps(abs(float(one(eltya))))

    @testset for eltyb in (Float64, ComplexF64, Int, (@static COMPREHENSIVE ? (Float32, ComplexF32) : ())...)
        raw_b = eltyb == Int ? rand(1:5, n, 2) : convert(Matrix{eltyb}, eltyb <: Complex ? complex.(breal, bimg) : breal)
        εb = eps(abs(float(one(eltyb))))
        ε = max(εa, εb)
        tab = promote_type(eltya, eltyb)

        @testset "QR decomposition of a Number" begin
            α = rand(eltyb)
            aα = fill(α, 1, 1)
            @test qr(α).Q * qr(α).R ≈ qr(aα).Q * qr(aα).R
            @test abs(qr(α).Q[1,1]) ≈ one(eltyb)
        end

        for (a, b) in ((raw_a, raw_b),
               (view(raw_a, 1:n-1, 1:n-1), view(raw_b, 1:n-1, 1)))
            a_1 = size(a, 1)
            @testset "QR decomposition (without pivoting)" begin
                qra   = @inferred qr(a)
                q, r  = qra.Q, qra.R
                @test_throws FieldError qra.Z
                @test q'*squareQ(q) ≈ Matrix(I, a_1, a_1)
                @test q*squareQ(q)' ≈ Matrix(I, a_1, a_1)
                @test q'*Matrix(1.0I, a_1, a_1)' ≈ squareQ(q)'
                @test squareQ(q)'q ≈ Matrix(I, a_1, a_1)
                @test Matrix(1.0I, a_1, a_1)'q' ≈ squareQ(q)'
                @test q*r ≈ a
                @test a*(qra\b) ≈ b atol=3000ε
                @test Array(qra) ≈ a
                sq = size(q.factors, 2)
                @test *(Matrix{eltyb}(I, sq, sq), adjoint(q)) * squareQ(q) ≈ Matrix(I, sq, sq) atol=5000ε
                if eltya != Int
                    @test Matrix{eltyb}(I, a_1, a_1)*q ≈ squareQ(convert(LinearAlgebra.AbstractQ{tab}, q))
                    ac = copy(a)
                    @test qr!(a[:, 1:5])\b == qr!(view(ac, :, 1:5))\b
                end
                qrstring = sprint((t, s) -> show(t, "text/plain", s), qra)
                rstring  = sprint((t, s) -> show(t, "text/plain", s), r)
                qstring  = sprint((t, s) -> show(t, "text/plain", s), q)
                @test qrstring == "$(summary(qra))\nQ factor:\n$qstring\nR factor:\n$rstring"
                # iterate
                q, r = qra
                @test q*r ≈ a
                # property names
                @test Base.propertynames(qra)       == (:R, :Q)
            end
            @testset "Thin QR decomposition (without pivoting)" begin
                qra   = @inferred qr(a[:, 1:n1], NoPivot())
                q,r   = qra.Q, qra.R
                @test_throws FieldError qra.Z
                @test q'*squareQ(q) ≈ Matrix(I, a_1, a_1)
                @test q'*rectangularQ(q) ≈ Matrix(I, a_1, n1)
                @test q*r ≈ a[:, 1:n1]
                @test q*b[1:n1] ≈ rectangularQ(q)*b[1:n1] atol=100ε
                @test q*b ≈ squareQ(q)*b atol=100ε
                if eltya != Int
                    @test Array{eltya}(q) ≈ rectangularQ(q)
                end
                @test_throws DimensionMismatch q*b[1:n1 + 1]
                @test_throws DimensionMismatch b[1:n1 + 1]*q'
                sq = size(q.factors, 2)
                @test *(UpperTriangular(Matrix{eltyb}(I, sq, sq)), adjoint(q))*squareQ(q) ≈ Matrix(I, n1, a_1) atol=5000ε
                if eltya != Int
                    @test Matrix{eltyb}(I, a_1, a_1)*q ≈ squareQ(convert(LinearAlgebra.AbstractQ{tab},q))
                end
                # iterate
                q, r = qra
                @test q*r ≈ a[:, 1:n1]
                # property names
                @test Base.propertynames(qra)       == (:R, :Q)
            end
            @testset "(Automatic) Fat (pivoted) QR decomposition" begin
                @inferred qr(a, ColumnNorm())

                qrpa  = factorize(a[1:n1,:])
                q,r = qrpa.Q, qrpa.R
                @test_throws FieldError qrpa.Z
                p = qrpa.p
                @test q'*squareQ(q) ≈ Matrix(I, n1, n1)
                @test q*squareQ(q)' ≈ Matrix(I, n1, n1)
                sq = size(q, 2);
                @test (UpperTriangular(Matrix{eltya}(I, sq, sq))*q')*squareQ(q) ≈ Matrix(I, n1, n1)
                @test q*r ≈ (isa(qrpa,QRPivoted) ? a[1:n1,p] : a[1:n1,:])
                @test q*r[:,invperm(p)] ≈ a[1:n1,:]
                @test q*r*transpose(qrpa.P) ≈ a[1:n1,:]
                @test a[1:n1,:]*(qrpa\b[1:n1]) ≈ b[1:n1] atol=5000ε
                @test Array(qrpa) ≈ a[1:5,:]
                if eltya != Int
                    @test Array{eltya}(q) ≈ Matrix(q)
                end
                @test_throws DimensionMismatch q*b[1:n1+1]
                @test_throws DimensionMismatch b[1:n1+1]*q'
                if eltya != Int
                    @test Matrix{eltyb}(I, n1, n1)*q ≈ squareQ(convert(LinearAlgebra.AbstractQ{tab},q))
                end
                # iterate
                q, r, p = qrpa
                @test q*r[:,invperm(p)] ≈ a[1:n1,:]
                # property names
                @test Base.propertynames(qrpa)       == (:R, :Q, :p, :P)
            end
            @testset "(Automatic) Thin (pivoted) QR decomposition" begin
                qrpa  = factorize(a[:,1:n1])
                q,r = qrpa.Q, qrpa.R
                @test_throws FieldError qrpa.Z
                p = qrpa.p
                @test q'*squareQ(q) ≈ Matrix(I, a_1, a_1)
                @test q*squareQ(q)' ≈ Matrix(I, a_1, a_1)
                @test q*r ≈ a[:,p]
                @test q*r[:,invperm(p)] ≈ a[:,1:n1]
                @test Array(qrpa) ≈ a[:,1:5]
                if eltya != Int
                    @test Array{eltya}(q) ≈ Matrix(q)
                end
                @test_throws DimensionMismatch q*b[1:n1+1]
                @test_throws DimensionMismatch b[1:n1+1]*q'
                sq = size(q.factors, 2)
                @test *(UpperTriangular(Matrix{eltyb}(I, sq, sq)), adjoint(q))*squareQ(q) ≈ Matrix(I, n1, a_1) atol=5000ε
                if eltya != Int
                    @test Matrix{eltyb}(I, a_1, a_1)*q ≈ squareQ(convert(LinearAlgebra.AbstractQ{tab},q))
                end
                qrstring = sprint((t, s) -> show(t, "text/plain", s), qrpa)
                rstring  = sprint((t, s) -> show(t, "text/plain", s), r)
                qstring  = sprint((t, s) -> show(t, "text/plain", s), q)
                pstring  = sprint((t, s) -> show(t, "text/plain", s), p)
                @test qrstring == "$(summary(qrpa))\nQ factor:\n$qstring\nR factor:\n$rstring\npermutation:\n$pstring"
                # iterate
                q, r, p = qrpa
                @test q*r[:,invperm(p)] ≈ a[:,1:n1]
                # property names
                @test Base.propertynames(qrpa)       == (:R, :Q, :p, :P)
            end
        end
        if eltya != Int
            @testset "Matmul with QR factorizations" begin
                a = raw_a
                qrpa = factorize(a[:,1:n1])
                q, r = qrpa.Q, qrpa.R
                @test rmul!(copy(squareQ(q)'), q) ≈ Matrix(I, n, n)
                @test_throws DimensionMismatch rmul!(Matrix{eltya}(I, n+1, n+1),q)
                @test rmul!(squareQ(q), adjoint(q)) ≈ Matrix(I, n, n)
                @test_throws DimensionMismatch rmul!(Matrix{eltya}(I, n+1, n+1), adjoint(q))
                @test_throws Union{BoundsError,ErrorException} size(q,-1)
                @test_throws DimensionMismatch LinearAlgebra.lmul!(q,zeros(eltya,n1+1))
                @test_throws DimensionMismatch LinearAlgebra.lmul!(adjoint(q), zeros(eltya,n1+1))

                b = similar(a); rand!(b)
                c = similar(a)
                d = similar(a[:,1:n1])
                @test mul!(c, q, b) ≈ q*b
                @test mul!(d, q, r) ≈ q*r ≈ a[:,qrpa.p]
                @test mul!(c, q', b) ≈ q'*b
                @test mul!(d, q', a[:,qrpa.p])[1:n1,:] ≈ r
                @test all(x -> abs(x) < ε*norm(a), d[n1+1:end,:])
                @test mul!(c, b, q) ≈ b*q
                @test mul!(c, b, q') ≈ b*q'
                @test_throws DimensionMismatch mul!(Matrix{eltya}(I, n+1, n), q, b)

                qra = qr(a[:,1:n1], NoPivot())
                q, r = qra.Q, qra.R
                @test rmul!(copy(squareQ(q)'), q) ≈ Matrix(I, n, n)
                @test_throws DimensionMismatch rmul!(Matrix{eltya}(I, n+1, n+1),q)
                @test rmul!(squareQ(q), adjoint(q)) ≈ Matrix(I, n, n)
                @test_throws DimensionMismatch rmul!(Matrix{eltya}(I, n+1, n+1),adjoint(q))
                @test_throws Union{BoundsError,ErrorException} size(q,-1)
                @test_throws DimensionMismatch q * Matrix{Int8}(I, n+4, n+4)

                @test mul!(c, q, b) ≈ q*b
                @test mul!(d, q, r) ≈ a[:,1:n1]
                @test mul!(c, q', b) ≈ q'*b
                @test mul!(d, q', a[:,1:n1])[1:n1,:] ≈ r
                @test all(x -> abs(x) < ε*norm(a), d[n1+1:end,:])
                @test mul!(c, b, q) ≈ b*q
                @test mul!(c, b, q') ≈ b*q'
                @test_throws DimensionMismatch mul!(Matrix{eltya}(I, n+1, n), q, b)

                b = similar(a[:,1]); rand!(b)
                c = similar(a[:,1])
                d = similar(a[:,1])
                @test mul!(c, q, b) ≈ q*b
                @test mul!(c, q', b) ≈ q'*b
                @test_throws DimensionMismatch mul!(Vector{eltya}(undef, n+1), q, b)
            end
        end
    end
end

@testset "transpose errors" begin
    @test_throws ArgumentError transpose(qr(randn(ComplexF64,3,3)))
    @test_throws ArgumentError transpose(qr(randn(ComplexF64,3,3), NoPivot()))
    @test_throws ArgumentError transpose(qr(big.(randn(ComplexF64,3,3))))
end

@testset "Issue 7304" begin
    A = [-√.5 -√.5; -√.5 √.5]
    Q = rectangularQ(qr(A).Q)
    @test norm(A-Q) < eps()
end

@testset "qr on AbstractVector" begin
    vr = [3.0, 4.0]
    for Tr in (Float32, Float64)
        for T in (Tr, Complex{Tr})
            v = convert(Vector{T}, vr)
            nv, nm = qr(v)
            @test norm(nv*Matrix(I, (2,2)) - [-0.6 -0.8; -0.8 0.6], Inf) < eps(Tr)
            @test nm == fill(-5.0, 1, 1)
        end
    end
end

@testset "QR on Ints" begin
    # not sure what to do about this edge case now that we build decompositions
    # for qr(...), so for now just commenting this out
    # @test qr(Int[]) == (Int[],1)

    B = rand(7,2)
    @test (1:7)\B ≈ Vector(1:7)\B
end

@testset "Issue 16520" begin
    @test_throws DimensionMismatch rand(3,2)\(1:5)
end

@testset "Issue 22810" begin
    A = zeros(1, 2)
    B = zeros(1, 1)
    @test A \ B == zeros(2, 1)
    @test qr(A, ColumnNorm()) \ B == zeros(2, 1)
end

@testset "Issue 24107" begin
    A = rand(200,2)
    @test A \ range(0, stop=1, length=200) == A \ Vector(range(0, stop=1, length=200))
end

@testset "Issue 24589. Promotion of rational matrices" begin
    A = rand(1//1:5//5, 4,3)
    @test Matrix(first(qr(A))) == Matrix(first(qr(float(A))))
end

@testset "Issue Test Factorization fallbacks for rectangular problems" begin
    A  = randn(3,2)
    Ac = copy(A')
    b  = randn(3)
    b0 = copy(b)
    c  = randn(2)
    B  = randn(3,3)
    B0 = copy(B)
    C  = randn(2,3)
    @test A \b ≈ ldiv!(c, qr(A ), b)
    @test b == b0
    @test A \B ≈ ldiv!(C, qr(A ), B)
    @test B == B0
    c0 = copy(c)
    C0 = copy(C)
    @test Ac\c ≈ ldiv!(b, qr(Ac, ColumnNorm()), c)
    @test c0 == c
    @test Ac\C ≈ ldiv!(B, qr(Ac, ColumnNorm()), C)
    @test C0 == C
end

@testset "Issue reflector of zero-length vector" begin
    a = [2.0]
    x = view(a,1:0)
    τ = LinearAlgebra.reflector!(view(x,1:0))
    @test τ == 0.0

    b = reshape([3.0],1,1)
    @test isempty(LinearAlgebra.reflectorApply!(x, τ, view(b,1:0,:)))
    @test b[1] == 3.0
end

@testset "det(Q::Union{QRCompactWYQ, QRPackedQ})" begin
    # 40 is the number larger than the default block size 36 of QRCompactWY
    @testset for n in [1:3; 40], m in [1:3; 40], pivot in (NoPivot(), ColumnNorm())
        @testset "real" begin
            @testset for k in 0:min(n, m, 5)
                A = cat(Array(I(k)), randn(n - k, m - k); dims=(1, 2))
                Q, = qr(A, pivot)
                @test det(Q) ≈ det(Q*Matrix(I, size(Q, 1), size(Q, 1)))
                @test abs(det(Q)) ≈ 1
            end
        end
        @testset "complex" begin
            @testset for k in 0:min(n, m, 5)
                A = cat(Array(I(k)), randn(ComplexF64, n - k, m - k); dims=(1, 2))
                Q, = qr(A, pivot)
                @test det(Q) ≈ det(Q*Matrix(I, size(Q, 1), size(Q, 1)))
                @test abs(det(Q)) ≈ 1
            end
        end
    end
end

@testset "inv(::AbstractQ)" begin
    for T in (Float64, ComplexF64)
        Q = qr(randn(T,5,5)).Q
        @test inv(Q) === Q'
        @test inv(Q)' === inv(Q') === Q
    end
end

@testset "QR factorization of Q" begin
    for T in (Float32, Float64, ComplexF32, ComplexF64)
        Q1, R1 = qr(randn(T,5,5))
        Q2, R2 = qr(Q1)
        @test Matrix(Q1) ≈ Matrix(Q2)
        @test R2 ≈ I
    end
end

@testset "Generation of orthogonal matrices" begin
    for T in (Float32, Float64)
        n = 5
        Q, R = qr(randn(T,n,n))
        O = Q * Diagonal(sign.(diag(R)))
        @test O' * O ≈ I
    end
end

@testset "Multiplication of Q by special matrices" begin
    for T in (Float32, Float64, ComplexF32, ComplexF64)
        n = 5
        Q, R = qr(randn(T,n,n))
        Qmat = Matrix(Q)
        D = Diagonal(randn(T,n))
        @test Q * D ≈ Qmat * D
        @test D * Q ≈ D * Qmat
        J = 2*I
        @test Q * J ≈ Qmat * J
        @test J * Q ≈ J * Qmat
    end
end

@testset "copyto! for Q" begin
    for T in (Float32, Float64, ComplexF32, ComplexF64)
        n = 5
        Q, R = qr(randn(T,n,n))
        Qmat = Matrix(Q)
        dest1 = Matrix{T}(undef, size(Q))
        copyto!(dest1, Q)
        @test dest1 ≈ Qmat
        dest2 = PermutedDimsArray(Matrix{T}(undef, size(Q)), (1, 2))
        copyto!(dest2, Q)
        @test dest2 ≈ Qmat
        dest3 = PermutedDimsArray(Matrix{T}(undef, size(Q)), (2, 1))
        copyto!(dest3, Q)
        @test dest3 ≈ Qmat
    end
end

@testset "adjoint of QR" begin
    n = 5
    B = randn(5, 2)

    @testset "size(b)=$(size(b))" for b in (B[:, 1], B)
        @testset "size(A)=$(size(A))" for A in (
            randn(n, n),
            # Wide problems become minimum norm (in x) problems similarly to LQ
            randn(n + 2, n),
            complex.(randn(n, n), randn(n, n)))

            @testset "QRCompactWY" begin
                F = qr(A)
                x = F'\b
                @test x ≈ A'\b
                @test length(size(x)) == length(size(b))
            end

            @testset "QR" begin
                F = LinearAlgebra.qrfactUnblocked!(copy(A))
                x = F'\b
                @test x ≈ A'\b
                @test length(size(x)) == length(size(b))
            end

            @testset "QRPivoted" begin
                F = LinearAlgebra.qr(A, ColumnNorm())
                x = F'\b
                @test x ≈ A'\b
                @test length(size(x)) == length(size(b))
            end
        end
        @test_throws DimensionMismatch("overdetermined systems are not supported")    qr(randn(n - 2, n))'\b
        @test_throws DimensionMismatch("arguments must have the same number of rows") qr(randn(n, n + 1))'\b
        @test_throws DimensionMismatch("overdetermined systems are not supported")    LinearAlgebra.qrfactUnblocked!(randn(n - 2, n))'\b
        @test_throws DimensionMismatch("arguments must have the same number of rows") LinearAlgebra.qrfactUnblocked!(randn(n, n + 1))'\b
        @test_throws DimensionMismatch("overdetermined systems are not supported")    qr(randn(n - 2, n), ColumnNorm())'\b
        @test_throws DimensionMismatch("arguments must have the same number of rows") qr(randn(n, n + 1), ColumnNorm())'\b
    end
end

@testset "issue #38974" begin
    A = qr(ones(3, 1))
    B = I(3)
    C = B*A.Q'
    @test C ≈ A.Q * Matrix(I, 3, 3)
    @test A.Q' * B ≈ A.Q * Matrix(I, 3, 3)
end

@testset "convert between eltypes" begin
    a = rand(Float64, 10, 5)
    qra = qr(a)
    qrwy = LinearAlgebra.QRCompactWY{Float32}(qra.factors, qra.T)
    @test Array(qrwy) ≈ Array(qr(Float32.(a)))
    @test eltype(qrwy.factors) == eltype(qrwy.T) == Float32
    qra = qr(a, ColumnNorm())
    qrp = QRPivoted{Float32}(qra.factors, qra.τ, qra.jpvt)
    @test Array(qrp) ≈ Array(qr(Float32.(a), ColumnNorm()))
    @test eltype(qrp.factors) == eltype(qrp.τ) == Float32
    a = rand(Float16, 10, 5)
    qra = qr(a)
    qrnonblas = QR{ComplexF16}(qra.factors, qra.τ)
    @test Array(qrnonblas) ≈ Array(qr(ComplexF16.(a)))
    @test eltype(qrnonblas.factors) == eltype(qrnonblas.τ) == ComplexF16
end

# We use approximate equals to get MKL.jl tests to pass.
@testset "optimized getindex for an AbstractQ" begin
    for T in [Float64, ComplexF64]
        Q = qr(rand(T, 4, 4))
        Q2 = Q.Q
        M = Matrix(Q2)
        for j in axes(M, 2)
            @test Q2[:, j] ≈ M[:, j]
            for i in axes(M, 1)
                @test Q2[i, :] ≈ M[i, :]
                @test Q2[i, j] ≈ M[i, j]
            end
        end
        @test Q2[:] ≈ M[:]
        @test Q2[:, :] ≈ M[:, :]
        @test Q2[:, :, :] ≈ M[:, :, :]
    end
    # Check that getindex works if copy returns itself (#44729)
    struct MyIdentity{T} <: LinearAlgebra.AbstractQ{T} end
    Base.size(::MyIdentity, dim::Integer) = dim in (1,2) ? 2 : 1
    Base.size(::MyIdentity) = (2, 2)
    Base.copy(J::MyIdentity) = J
    LinearAlgebra.lmul!(::MyIdentity{T}, M::Array{T}) where {T} = M
    @test MyIdentity{Float64}()[1,:] == [1.0, 0.0]
end

@testset "issue #48911" begin
    # testcase in the original issue
    # test ldiv!(::QRPivoted, ::AbstractVector)
    A = Complex{BigFloat}[1+im 1-im]
    b = Complex{BigFloat}[3+im]
    x = A\b
    AF = Complex{Float64}[1+im 1-im]
    bf = Complex{Float64}[3+im]
    xf = AF\bf
    @test x ≈ xf

    # test ldiv!(::QRPivoted, ::AbstractVector)
    A = Complex{BigFloat}[1+im 2-2im 3+3im; 4-4im 5+5im 6-6im]
    b = Complex{BigFloat}[1+im; 0]
    x = A\b
    AF = Complex{Float64}[1+im 2-2im 3+3im; 4-4im 5+5im 6-6im]
    bf = Complex{Float64}[1+im; 0]
    xf = AF\bf
    @test x ≈ xf

    # test ldiv!(::QRPivoted, ::AbstractMatrix)
    C = Complex{BigFloat}[1+im 2-2im 3+3im; 4-4im 5+5im 6-6im]
    D = Complex{BigFloat}[1+im 1-im; 0 0]
    x = C\D
    CF = Complex{Float64}[1+im 2-2im 3+3im; 4-4im 5+5im 6-6im]
    DF = Complex{Float64}[1+im 1-im; 0 0]
    xf = CF\DF
    @test x ≈ xf
end

@testset "ldiv! checks the size of the right-hand side (LinearAlgebra.jl#616)" begin
    for T in (Float64, ComplexF64, BigFloat)
        # tall: the right-hand side must have exactly m rows
        A = randn(T, 5, 3)
        for F in (LinearAlgebra.qrfactUnblocked!(copy(A)), qr(A, ColumnNorm()))
            @test_throws DimensionMismatch ldiv!(F, randn(T, 6))
            @test_throws DimensionMismatch ldiv!(F, randn(T, 4))
            @test_throws DimensionMismatch ldiv!(F, randn(T, 6, 2))
            b = randn(T, 5)
            @test ldiv!(F, copy(b))[1:3] ≈ A \ b
        end
        # wide: the right-hand side must have exactly n rows to hold the solution
        W = randn(T, 3, 5)
        for F in (LinearAlgebra.qrfactUnblocked!(copy(W)), qr(W, ColumnNorm()))
            @test_throws DimensionMismatch ldiv!(F, randn(T, 3))
            @test_throws DimensionMismatch ldiv!(F, randn(T, 4, 2))
            @test_throws DimensionMismatch ldiv!(F, randn(T, 6))
            @test_throws DimensionMismatch ldiv!(F, randn(T, 6, 2))
            b = randn(T, 3)
            @test W * ldiv!(F, [b; zeros(T, 2)]) ≈ b
        end
    end
end

@testset "issue #53451" begin
    # in the issue it was noted that QR factorizations of zero-column matrices
    # were possible, but zero row-matrices errored, because LAPACK does not
    # accept these empty matrices. now, the `geqrt!` call should be forwarded only
    # if both matrix dimensions are positive.

    for dimA in (0, 1, 2, 4)
        for F in (Float32, Float64, ComplexF32, ComplexF64, BigFloat)
            # this should have worked before, Q is square, and R is 0 × 0:
            A_zero_cols = rand(F, dimA, 0)
            qr_zero_cols = qr(A_zero_cols)
            @test size(qr_zero_cols.Q) == (dimA, dimA)
            @test size(qr_zero_cols.R) == (0, 0)
            @test qr_zero_cols.Q == LinearAlgebra.I(dimA)

            # this should work now, Q is 0 × 0, and R has `dimA` columns:
            A_zero_rows = rand(F, 0, dimA)
            qr_zero_rows = qr(A_zero_rows)
            @test size(qr_zero_rows.Q) == (0, 0)
            @test size(qr_zero_rows.R) == (0, dimA)
        end
    end
end

@testset "issue #53214" begin
    # Test that the rank of a QRPivoted matrix is computed correctly
    @test rank(qr([1.0 0.0; 0.0 1.0], ColumnNorm())) == 2
    @test rank(qr([1.0 0.0; 0.0 0.9], ColumnNorm()), rtol=0.95) == 1
    @test rank(qr([1.0 0.0; 0.0 0.9], ColumnNorm()), atol=0.95) == 1
    @test rank(qr([1.0 0.0; 0.0 1.0], ColumnNorm()), rtol=1.01) == 0
    @test rank(qr([1.0 0.0; 0.0 1.0], ColumnNorm()), atol=1.01) == 0

    @test rank(qr([1.0 2.0; 2.0 4.0], ColumnNorm())) == 1
    @test rank(qr([1.0 2.0 3.0; 4.0 5.0 6.0 ; 7.0 8.0 9.0], ColumnNorm())) == 2
end

@testset "nullspace(::QRPivoted)" begin
    @testset for elty in (Float32, Float64, ComplexF32, ComplexF64)
        ε = eps(real(elty))
        # tall rank-deficient, wide, full column rank
        for (m, k, nc) in ((n, n1-1, n1+2), (n1+2, n1+2, n), (n, n1, n1))
            A = convert(Matrix{elty}, randn(m, k) * randn(k, nc))
            F = qr(A, ColumnNorm())
            N = nullspace(F)
            @test eltype(N) == elty
            @test size(N) == (nc, nc - rank(F))
            @test size(N, 2) == size(nullspace(A), 2)
            @test norm(A * N, Inf) ≤ 100 * nc * ε * opnorm(A, Inf)
            @test N' * N ≈ I atol = 100 * ε
            # same subspace as the SVD-based result: compare orthogonal projectors,
            # whose perturbation scales with the condition of the nonzero part of A
            Ns = nullspace(A)
            s = svdvals(A)
            κ = s[1] / s[nc - size(N, 2)]
            @test norm(N * N' - Ns * Ns', Inf) ≤ 100 * nc * ε * κ
        end
        @test nullspace(qr(zeros(elty, 3, 3), ColumnNorm())) == Matrix(I, 3, 3)
        @test nullspace(qr(zeros(elty, 0, 3), ColumnNorm())) == Matrix(I, 3, 3)
        @test size(nullspace(qr(zeros(elty, 3, 0), ColumnNorm()))) == (0, 0)
    end
    # tolerances are forwarded to rank
    F = qr([1.0 0.0; 0.0 0.9], ColumnNorm())
    @test size(nullspace(F), 2) == 0
    @test size(nullspace(F; rtol=0.95), 2) == 1
    @test size(nullspace(F; atol=0.95), 2) == 1
    @test abs.(nullspace(F; atol=0.95)) ≈ [0.0; 1.0;;]
    @test size(nullspace(F; atol=1.01), 2) == 2
end

@testset "nullspace!(::QRPivoted)" begin
    qrcopy(F) = QRPivoted(copy(F.factors), copy(F.τ), copy(F.p))
    @testset for elty in (Float32, Float64, ComplexF32, ComplexF64, BigFloat)
        ε = eps(real(elty))
        # square/tall (result shares memory with F) and wide (result is allocated); the
        # nullities include ones larger than the block size of the orthonormalization
        sizes = ((n, n1-1, n1+2), (3n, n1, 2n), (100, 10, 90), (90, 60, 100), (n1+2, n1+2, n), (n, n1, n1))
        for (m, k, nc) in (elty === BigFloat ? sizes[[1, 2, 5, 6]] : sizes)
            A = convert(Matrix{elty}, randn(m, k) * randn(k, nc))
            F = qr(A, ColumnNorm())
            N = nullspace(F)
            N! = nullspace!(qrcopy(F))
            @test size(N!) == size(N)
            @test eltype(N!) == elty
            @test norm(A * N!, Inf) ≤ 100 * nc * ε * opnorm(A, Inf)
            @test N!' * N! ≈ I atol = 100 * ε
            @test N! * N!' ≈ N * N'
            if m ≥ nc
                G = qrcopy(F)
                @test parent(nullspace!(G)) === G.factors
            end
        end
        @test nullspace!(qr(zeros(elty, 3, 3), ColumnNorm())) == -Matrix(I, 3, 3)
        @test nullspace!(qr(zeros(elty, 0, 3), ColumnNorm())) == Matrix(I, 3, 3)
        @test size(nullspace!(qr(zeros(elty, 3, 0), ColumnNorm()))) == (0, 0)
        @test size(nullspace!(qr(elty[1 0; 0 1; 1 1], ColumnNorm()))) == (2, 0)
    end
    # tolerances are forwarded to rank
    F = qr([1.0 0.0; 0.0 0.9], ColumnNorm())
    @test size(nullspace!(qrcopy(F)), 2) == 0
    @test size(nullspace!(qrcopy(F); rtol=0.95), 2) == 1
    @test abs.(nullspace!(qrcopy(F); atol=0.95)) ≈ [0.0; 1.0;;]
    @test size(nullspace!(qrcopy(F); atol=1.01), 2) == 2
    # worst case of column pivoting: R₁₁ = I - triu(ones, 1) has (R₁₁⁻¹)ᵢⱼ = 2^(j-i-1), so
    # ‖R₁₁ \ R₁₂‖ grows like 2^r; beyond about 1/ε, Gram-Schmidt loses orthogonality
    @testset "Householder fallback for large ‖R₁₁ \\ R₁₂‖ ($T)" for T in (Float32, Float64)
        function adversarial(r, k)
            R = zeros(T, r + k, r + k)
            R[1:r, 1:r] = I - triu(ones(T, r, r), 1)
            R[1:r, r+1:end] .= one(T)
            return QRPivoted(R, zeros(T, r + k), collect(1:r+k)) # τ = 0: Q = I, no pivoting
        end
        ε = eps(T)
        # below the threshold ‖R₁₁ \\ R₁₂‖ ≤ 1/(100ε): Gram-Schmidt, which also keeps the
        # residual small; the result shares memory with F
        r = floor(Int, -log2(ε)) - 8
        A = Matrix(adversarial(r, 5))
        F = adversarial(r, 5)
        N = nullspace!(F)
        @test parent(N) === F.factors
        @test N' * N ≈ I atol = 100 * ε
        @test norm(A * N) ≤ 100 * r * ε * norm(A)
        # above the threshold: Householder, which keeps the basis orthonormal
        for r in (T === Float32 ? (30, 40) : (60, 70))
            F = adversarial(r, 5)
            N = nullspace!(F)
            @test parent(N) isa Matrix{T} && parent(N) !== F.factors
            @test size(N) == (r + 5, 5)
            @test N' * N ≈ I atol = 100 * ε
        end
    end
    # the result is a view in all cases: shared with F, allocated (m < n), empty and full rank
    for (m, nc) in ((10, 6), (6, 10), (0, 3), (10, 3))
        A = m == 10 && nc == 3 ? randn(m, nc) : randn(m, 2) * randn(2, nc)
        @test (@inferred nullspace!(qr(A, ColumnNorm()))) isa SubArray{Float64,2,Matrix{Float64}}
    end
    # memory reuse: no n×(n-r) buffer for m ≥ n, only the result for m < n
    for (m, nc, r) in ((200, 150, 60), (300, 200, 190), (100, 150, 60))
        A = randn(m, r) * randn(r, nc)
        F = qr(A, ColumnNorm())
        nullspace!(qrcopy(F))
        G = qrcopy(F)
        bytes = @allocated nullspace!(G)
        @test bytes < (m ≥ nc ? 1 : 2) * sizeof(Float64) * nc * (nc - r)
    end
end

@testset "cond of QR factorizations" begin
    @testset for elty in (Float32, Float64, ComplexF32, ComplexF64)
        ε = eps(real(elty))
        for A in (convert(Matrix{elty}, areal), convert(Matrix{elty}, areal[:, 1:n1]),
                  convert(Matrix{elty}, areal[1:n1, :]))
            κ = cond(A)
            for F in (qr(A), qr(A, ColumnNorm()))
                @test cond(F) ≈ κ rtol = 100 * ε * κ
                @test cond(F, 2) ≈ κ rtol = 100 * ε * κ
                @test_throws ArgumentError cond(F, 1)
                @test_throws ArgumentError cond(F, Inf)
            end
        end
    end
    for A in (zeros(2, 2), [0.0 0.0; 1.0 1.0])
        @test cond(qr(A, ColumnNorm())) == Inf
        @test cond(qr(A)) == Inf
    end
end

@testset "generic lmul!/rmul! with QRPackedQ and its adjoint" begin
    @testset "matches LAPACK: $elty, ($m,$n)" for
            elty in (Float32, Float64, ComplexF32, ComplexF64),
            (m, n) in ((7, 4), (4, 7), (5, 5), (1, 1), (8, 1), (1, 6), (13, 6), (40, 37))
        A = elty <: Complex ? complex.(randn(m, n), randn(m, n)) : randn(m, n)
        Q = qr(convert(Matrix{elty}, A), ColumnNorm()).Q
        for p in (1, 3)
            B = elty <: Complex ? complex.(randn(m, p), randn(m, p)) : randn(m, p)
            B = convert(Matrix{elty}, B)
            @test _lqmul!(Q, copy(B), Val(false)) ≈ lmul!(Q, copy(B))
            @test _lqmul!(Q, copy(B), Val(true)) ≈ lmul!(Q', copy(B))
            C = elty <: Complex ? complex.(randn(p, m), randn(p, m)) : randn(p, m)
            C = convert(Matrix{elty}, C)
            @test _rqmul!(copy(C), Q, Val(false)) ≈ rmul!(copy(C), Q)
            @test _rqmul!(copy(C), Q, Val(true)) ≈ rmul!(copy(C), Q')
        end
        b = elty <: Complex ? complex.(randn(m), randn(m)) : randn(m)
        b = convert(Vector{elty}, b)
        @test _lqmul!(Q, copy(b), Val(false)) ≈ lmul!(Q, copy(b))
        @test _lqmul!(Q, copy(b), Val(true)) ≈ lmul!(Q', copy(b))
    end

    # The scalar τᵢ sits between the vectors in `Hᵢ = I - vᵢτᵢvᵢ'`, so `lmul!` applies it as
    # `vᵢ*(τᵢ*(vᵢ'B))` while `rmul!` applies it as `((A*vᵢ)*τᵢ)*vᵢ'`. Commutative element
    # types cannot distinguish the two, hence the quaternion check.
    @testset "non-commutative element type: ($m,$k)" for (m, k) in ((6, 4), (5, 5), (8, 3), (7, 2))
        QT = Quaternion{Float64}
        V = tril([randn(QT) for _ in CartesianIndices((m, k))], -1) + Matrix{QT}(I, m, k)
        τ = [randn(QT) for _ in 1:k]
        Qref = Matrix{QT}(I, m, m)
        for i in 1:k
            v = V[:, i]
            Qref = Qref * (Matrix{QT}(I, m, m) - (v .* τ[i]) * v')
        end
        Q = QRPackedQ(V, τ)
        for p in (1, 3)
            B = [randn(QT) for _ in CartesianIndices((m, p))]
            @test _lqmul!(Q, copy(B), Val(false)) ≈ Qref * B
            @test _lqmul!(Q, copy(B), Val(true)) ≈ Qref' * B
            A = [randn(QT) for _ in CartesianIndices((p, m))]
            @test _rqmul!(copy(A), Q, Val(false)) ≈ A * Qref
            @test _rqmul!(copy(A), Q, Val(true)) ≈ A * Qref'
        end
    end
end

function bigfloat_wy_reflectors(m, n, nb)
    factors = big.(qr(randn(m, n), NoPivot(); blocksize=1).factors)
    k = min(m, n)
    V = tril(factors[:, 1:k], -1) + Matrix{BigFloat}(I, m, k)
    τ = BigFloat[2 / (V[:,i]'V[:,i]) for i in 1:k]
    T = zeros(BigFloat, nb, k)
    for k0 in 0:nb:k-1
        nj = min(nb, k - k0)
        for i in 1:nj
            Tj = view(T, 1:i-1, k0+1:k0+i-1)  # the current block's T so far
            T[1:i-1, k0+i] = -τ[k0+i] * (UpperTriangular(Tj) * (V[:, k0+1:k0+i-1]'V[:, k0+i]))
            T[i, k0+i] = τ[k0+i]
        end
    end
    return QRCompactWYQ(factors, T), QRPackedQ(factors, τ)
end

@testset "generic lmul! with QRCompactWYQ and its adjoint" begin
    # the generic implementation must reproduce LAPACK's `gemqrt!`
    @testset "matches LAPACK: $elty, ($m,$n), blocksize=$bs" for
            elty in (Float32, Float64, ComplexF32, ComplexF64),
            (m, n) in ((7, 4), (4, 7), (5, 5), (1, 1), (8, 1), (1, 6), (40, 37)),
            bs in (1, 2, 3, 36)
        A = elty <: Complex ? complex.(randn(m, n), randn(m, n)) : randn(m, n)
        Q = qr(convert(Matrix{elty}, A), NoPivot(); blocksize=bs).Q
        for nB in (1, 3)
            B = elty <: Complex ? complex.(randn(m, nB), randn(m, nB)) : randn(m, nB)
            B = convert(Matrix{elty}, B)
            @test _lqmul!(Q, copy(B), Val(false)) ≈ lmul!(Q, copy(B))
            @test _lqmul!(Q, copy(B), Val(true)) ≈ lmul!(Q', copy(B))
        end
        b = elty <: Complex ? complex.(randn(m), randn(m)) : randn(m)
        b = convert(Vector{elty}, b)
        @test _lqmul!(Q, copy(b), Val(false)) ≈ lmul!(Q, copy(b))
        @test _lqmul!(Q, copy(b), Val(true)) ≈ lmul!(Q', copy(b))
    end

    # ... and must be the method selected for non-BLAS-compatible arguments
    @testset "dispatch for non-BLAS eltypes" begin
        m, n = 9, 5
        Q = qr(randn(m, n), NoPivot(); blocksize=2).Q
        Qm = lmul!(Q, Matrix{Float64}(I, m, m))
        for B in (big.(randn(m, 3)), big.(randn(m)))
            @test lmul!(Q, copy(B)) ≈ Qm * B rtol=1e-12
            @test lmul!(Q', copy(B)) ≈ Qm' * B rtol=1e-12
            # `*` promotes `Q` to `BigFloat` and so reaches the generic methods too
            @test Q * B ≈ Qm * B rtol=1e-12
            @test Q' * B ≈ Qm' * B rtol=1e-12
        end
    end

    # compare the blocked application against the unblocked one at full precision,
    # using reflectors (V, τ) that are orthogonal up to `BigFloat` accuracy
    @testset "blocked vs. unblocked in BigFloat: ($m,$n), nb=$nb" for
            (m, n) in ((9, 5), (5, 9), (8, 8), (13, 6)), nb in (1, 2, 3, 5, 13)
        Qc, Qp = bigfloat_wy_reflectors(m, n, nb)
        for B in (big.(randn(m, 4)), big.(randn(m)))
            @test lmul!(Qc, copy(B)) ≈ lmul!(Qp, copy(B))
            @test lmul!(Qc', copy(B)) ≈ lmul!(Qp', copy(B))
            @test Qc * B ≈ Qp * B
            @test Qc' * B ≈ Qp' * B
        end
        Id = Matrix{BigFloat}(I, m, m)
        @test lmul!(Qc', lmul!(Qc, copy(Id))) ≈ Id
        @test lmul!(Qc, lmul!(Qc', copy(Id))) ≈ Id
    end

    @testset "dimension mismatch" begin
        Q = qr(randn(7, 4), NoPivot(); blocksize=2).Q
        @test_throws DimensionMismatch lmul!(Q, big.(randn(6, 2)))
        @test_throws DimensionMismatch lmul!(Q', big.(randn(6, 2)))
        @test_throws DimensionMismatch lmul!(Q, big.(randn(6)))
        @test_throws DimensionMismatch lmul!(Q', big.(randn(6)))
        # a T factor declaring more reflectors than `factors` has rows
        Qi = QRCompactWYQ(randn(2, 3), randn(1, 5))
        @test_throws DimensionMismatch lmul!(Qi, big.(randn(2, 2)))
        @test_throws DimensionMismatch lmul!(Qi', big.(randn(2, 2)))
    end
end

@testset "generic rmul! with QRCompactWYQ and its adjoint" begin
    @testset "matches LAPACK: $elty, ($m,$n), blocksize=$bs" for
            elty in (Float32, Float64, ComplexF32, ComplexF64),
            (m, n) in ((7, 4), (4, 7), (5, 5), (1, 1), (8, 1), (1, 6), (40, 37)),
            bs in (1, 2, 3, 36)
        A = elty <: Complex ? complex.(randn(m, n), randn(m, n)) : randn(m, n)
        Q = qr(convert(Matrix{elty}, A), NoPivot(); blocksize=bs).Q   # Q is m×m
        for mA in (1, 3)
            B = elty <: Complex ? complex.(randn(mA, m), randn(mA, m)) : randn(mA, m)
            B = convert(Matrix{elty}, B)
            @test _rqmul!(copy(B), Q, Val(false)) ≈ rmul!(copy(B), Q)
            @test _rqmul!(copy(B), Q, Val(true)) ≈ rmul!(copy(B), Q')
        end
    end

    @testset "dispatch for non-BLAS eltypes" begin
        m, n = 9, 5
        Q = qr(randn(m, n), NoPivot(); blocksize=2).Q
        Qm = lmul!(Q, Matrix{Float64}(I, m, m))
        A = big.(randn(4, m))
        @test rmul!(copy(A), Q) ≈ A * Qm rtol=1e-12
        @test rmul!(copy(A), Q') ≈ A * Qm' rtol=1e-12
        # `*` promotes `Q` to `BigFloat` and so reaches the generic methods too
        @test A * Q ≈ A * Qm rtol=1e-12
        @test A * Q' ≈ A * Qm' rtol=1e-12
    end

    @testset "blocked vs. unblocked in BigFloat: ($m,$n), nb=$nb" for
            (m, n) in ((9, 5), (5, 9), (8, 8), (13, 6)), nb in (1, 2, 3, 5, 13)
        Qc, Qp = bigfloat_wy_reflectors(m, n, nb)
        for A in (big.(randn(4, m)), big.(randn(1, m)))
            @test rmul!(copy(A), Qc) ≈ rmul!(copy(A), Qp)
            @test rmul!(copy(A), Qc') ≈ rmul!(copy(A), Qp')
            @test A * Qc ≈ A * Qp
            @test A * Qc' ≈ A * Qp'
        end
        Id = Matrix{BigFloat}(I, m, m)
        @test rmul!(rmul!(copy(Id), Qc), Qc') ≈ Id
        @test rmul!(rmul!(copy(Id), Qc'), Qc) ≈ Id
        # right- and left-multiplication have to be consistent: A*Q == (Q'*A')'
        A = big.(randn(4, m))
        @test rmul!(copy(A), Qc) ≈ collect(lmul!(Qc', collect(A'))')
        @test rmul!(copy(A), Qc') ≈ collect(lmul!(Qc, collect(A'))')
    end

    # `qsize_check` lets `Q*B` and `A*Q'` also take the operand with `size(Q.factors, 2)`
    # rows resp. columns, which `mul!` zero-extends to the full `mQ`. For a QR
    # factorization of a tall matrix that is the smaller dimension, and the path is
    # reachable only through `*`, never through `lmul!`/`rmul!`.
    @testset "flexible operand size via *: $elty, ($m,$n), blocksize=$bs" for
            elty in (Float64, ComplexF64),
            (m, n) in ((7, 4), (6, 2), (5, 1), (40, 37)),
            bs in (1, 2, 36)
        # `Q` is factorized by LAPACK, but the `BigFloat` operands make `*` promote it
        # (there is no mixed-eltype `mul!` for an `AbstractQ`) and zero-extend, so the
        # multiplication itself runs through the generic methods. `Qsq` stays an
        # independent `Float64`-accurate reference, hence the tolerance
        eltb = elty <: Complex ? Complex{BigFloat} : BigFloat
        A = elty <: Complex ? complex.(randn(m, n), randn(m, n)) : randn(m, n)
        Q = qr(convert(Matrix{elty}, A), NoPivot(); blocksize=bs).Q   # Q is m×m
        Qsq = Matrix(Q * I)
        p = 3
        B = elty <: Complex ? complex.(randn(n, p), randn(n, p)) : randn(n, p)
        B = convert(Matrix{eltb}, B)
        @test Q * B ≈ Qsq * [B; zeros(eltb, m - n, p)] rtol=1e-12
        @test size(Q * B) == (m, p)
        C = elty <: Complex ? complex.(randn(p, n), randn(p, n)) : randn(p, n)
        C = convert(Matrix{eltb}, C)
        @test C * Q' ≈ [C zeros(eltb, p, m - n)] * Qsq' rtol=1e-12
        @test size(C * Q') == (p, m)
        b = elty <: Complex ? complex.(randn(n), randn(n)) : randn(n)
        b = convert(Vector{eltb}, b)
        @test Q * b ≈ Qsq * [b; zeros(eltb, m - n)] rtol=1e-12
        # the other two directions admit only the full size
        @test_throws DimensionMismatch Q' * B
        @test_throws DimensionMismatch C * Q
    end

    @testset "dimension mismatch" begin
        Q = qr(randn(7, 4), NoPivot(); blocksize=2).Q
        @test_throws DimensionMismatch rmul!(big.(randn(3, 6)), Q)
        @test_throws DimensionMismatch rmul!(big.(randn(3, 6)), Q')
        # a T factor declaring more reflectors than `factors` has rows
        Qi = QRCompactWYQ(randn(2, 3), randn(1, 5))
        @test_throws DimensionMismatch rmul!(big.(randn(3, 2)), Qi)
        @test_throws DimensionMismatch rmul!(big.(randn(3, 2)), Qi')
    end
end

# The compact WY identity `Q = ∏(I - vᵢτᵢvᵢ') = ∏(I - VⱼTⱼVⱼ')` holds over a
# non-commutative ring as long as every product keeps its operand order. `T` is built with
# `τᵢ` on the right, as `t = -Tⱼ*(Vⱼ'vᵢ)*τᵢ`, which is what the reflector convention
# `Hᵢ = I - vᵢτᵢvᵢ'` requires; commutative element types cannot tell the orders apart.
function quaternion_wy_factors(m, k, nb)
    QT = Quaternion{Float64}
    V = tril([randn(QT) for _ in CartesianIndices((m, k))], -1) + Matrix{QT}(I, m, k)
    τ = [randn(QT) for _ in 1:k]
    T = zeros(QT, nb, k)
    for k0 in 0:nb:k-1
        nj = min(nb, k - k0)
        for i in 1:nj
            if i > 1
                Tprev = T[1:i-1, k0+1:k0+i-1]
                T[1:i-1, k0+i] = -(Tprev * (V[:, k0+1:k0+i-1]' * V[:, k0+i]) * τ[k0+i])
            end
            T[i, k0+i] = τ[k0+i]
        end
    end
    # the reference Q = H_1 H_2 ⋯ H_k, assembled from explicit matrix products
    Qref = Matrix{QT}(I, m, m)
    for i in 1:k
        v = V[:, i]
        Qref = Qref * (Matrix{QT}(I, m, m) - (v .* τ[i]) * v')
    end
    return V, τ, T, Qref
end

@testset "non-commutative element type: ($m,$k), nb=$nb" for
        (m, k) in ((6, 4), (5, 5), (8, 3)), nb in (1, 2, 3, 5)
    nb > k && continue
    V, τ, T, Qref = quaternion_wy_factors(m, k, nb)
    Q = QRCompactWYQ(V, T)
    # Anchor the hand-built reference against the pre-existing `QRPackedQ` kernel, which is
    # independent of everything under test here, so that a consistent mistake in the helper
    # cannot make a wrong kernel look right.
    let P = QRPackedQ(V, τ), B = [randn(Quaternion{Float64}) for _ in CartesianIndices((m, 2))]
        @test lmul!(P, copy(B)) ≈ Qref * B
        @test lmul!(P', copy(B)) ≈ Qref' * B
        A = [randn(Quaternion{Float64}) for _ in CartesianIndices((2, m))]
        @test rmul!(copy(A), P) ≈ A * Qref
        @test rmul!(copy(A), P') ≈ A * Qref'
    end
    if nb == k   # a single block: the WY identity can be checked directly
        @test Qref ≈ Matrix{Quaternion{Float64}}(I, m, m) - V * (T[1:k, 1:k] * V')
    end
    for p in (1, 3)
        B = [randn(Quaternion{Float64}) for _ in CartesianIndices((m, p))]
        @test _lqmul!(Q, copy(B), Val(false)) ≈ Qref * B
        @test _lqmul!(Q, copy(B), Val(true)) ≈ Qref' * B
        A = [randn(Quaternion{Float64}) for _ in CartesianIndices((p, m))]
        @test _rqmul!(copy(A), Q, Val(false)) ≈ A * Qref
        @test _rqmul!(copy(A), Q, Val(true)) ≈ A * Qref'
    end
end

@testset "abstract eltypes are promoted according to the stored values (#287)" begin
    A = Real[1.0 big(floatmax(Float64))+1; 1.0 big(1.0)]
    F = qr(A)
    @test F isa QR{BigFloat}
    @test all(isfinite, F.R)
    @test F.Q * F.R ≈ convert(Matrix{BigFloat}, A)
    @test qr(Number[1 im; 1 2]).R ≈ qr(ComplexF64[1 im; 1 2]).R
end

@testset "right-hand sides with a different eltype than the factorization" begin
    A = [4.0 1.0 2.0; 1.0 3.0 0.5; 2.0 0.5 5.0]
    b = [1.0, 2.0, 3.0]
    B = [1.0 2.0; 3.0 4.0; 5.0 6.0]
    # the right-hand side carries units, the factorization does not
    for (M, rhs) in ((A, b), (A, B), (A[:, 1:2], b), (A[:, 1:2], B), (A[1:2, :], b[1:2]), (A[1:2, :], B[1:2, :]))
        X = M \ rhs
        for F in (qr(M), qr(M, ColumnNorm()), LinearAlgebra.qrfactUnblocked!(copy(M)))
            # `qr` without pivoting does not support wide systems
            F isa QRCompactWY && size(M, 1) < size(M, 2) && continue
            x = F \ Furlong.(rhs)
            @test x isa Array{Furlong{1,Float64},ndims(rhs)}
            @test map(x -> x.val, x) ≈ X
        end
    end
    # vector-valued elements of the right-hand side (#904): the solution is the solution for
    # each component
    for (M, rhs) in ((A, B), (A[:, 1:2], B), (A[1:2, :], B[1:2, :]))
        m, n = size(M)
        X = M \ rhs
        bs = [SizedArray{(2,)}(rhs[i, :]) for i in 1:m]
        Bs = [SizedArray{(2,)}([rhs[i, j], -rhs[i, j]]) for i in 1:m, j in axes(rhs, 2)]
        for F in (qr(M), qr(M, ColumnNorm()), LinearAlgebra.qrfactUnblocked!(copy(M)))
            F isa QRCompactWY && m < n && continue
            # `ldiv!` needs a buffer of the size of the solution for wide systems
            x = ldiv!(F, vcat(bs, fill(zero(bs[1]), max(n - m, 0))))
            @test x isa Vector{<:SizedArray{(2,),Float64}}
            @test map(x -> x.data[1], x[1:n]) ≈ X[:, 1]
            @test map(x -> x.data[2], x[1:n]) ≈ X[:, 2]
            Y = ldiv!(F, vcat(Bs, fill(zero(bs[1]), max(n - m, 0), size(Bs, 2))))
            @test Y isa Matrix{<:SizedArray{(2,),Float64}}
            @test map(y -> y.data[1], Y[1:n, :]) ≈ X
            @test map(y -> y.data[2], Y[1:n, :]) ≈ -X
            Q = F.Q
            y = lmul!(Q, copy(bs))
            @test all(i -> y[i].data ≈ (Q * rhs)[i, :], 1:m)
            y = lmul!(Q', copy(bs))
            @test all(i -> y[i].data ≈ (Q' * rhs)[i, :], 1:m)
        end
    end
end

@testset "powers of Q from square, tall and wide matrices" begin
    for T in (Float64, ComplexF64, BigFloat), sz in ((5, 5), (6, 3), (3, 6))
        Q = qr(randn(T, sz...)).Q
        Qm = Q*I
        @test size(Qm) == (sz[1], sz[1])
        for p in (-3, -2, -1, 0, 1, 2, 3, 4)
            @test (Q^p)::Matrix{T} ≈ Qm^p
            @test (Q'^p)::Matrix{T} ≈ Qm'^p
        end
    end
end

@testset "ldiv! corner cases" begin
    # rank-revealing solve with an empty factorization or right hand side
    F = qr([1.0 2; 3 4; 5 6], ColumnNorm())
    B = zeros(3, 0)
    @test ldiv!(F, B, 1e-8) === (B, 0)
    G = qr(zeros(3, 0), ColumnNorm())
    C = ones(3, 2)
    @test ldiv!(G, C, 1e-8) === (C, 0)
    @test qr(zeros(0, 0)) \ zeros(0) == zeros(0)
    @test qr(zeros(BigFloat, 0, 0), ColumnNorm()) \ BigFloat[] == BigFloat[]
    @test_throws DimensionMismatch ldiv!(qr([1.0 2; 3 4])', ones(3))
end

@testset "lmul! and rmul! with QR" begin
    for T in (Float64, ComplexF64, BigFloat)
        A = T <: Complex ? T[1 2im 3; 4 5 6-im; 7+im 8 10] : T[1 2 3; 4 5 6; 7 8 10]
        B = T <: Complex ? T[1 2im; 3 4; 5-im 6] : T[1 2; 3 4; 5 6]
        b = B[:, 1]
        C = permutedims(B)
        for F in (qr(A), qr(A, ColumnNorm()))
            @test lmul!(F, copy(B)) ≈ A * B
            @test lmul!(F, copy(b)) ≈ A * b
            @test rmul!(copy(C), F) ≈ C * A
        end
        At = A[:, 1:2]
        for F in (qr(At), qr(At, ColumnNorm()))
            @test rmul!(copy(C), F)[:, 1:2] ≈ C * At
        end
    end
    F = qr(ones(3, 2))
    @test_throws DimensionMismatch lmul!(F, ones(2))
    @test_throws DimensionMismatch rmul!(ones(2, 2), F)
    @test_throws DimensionMismatch rmul!(ones(2, 2), qr(ones(2, 3)))
end

end # module TestQR
