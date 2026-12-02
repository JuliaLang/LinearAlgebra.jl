# This file is a part of Julia. License is MIT: https://julialang.org/license

module TestSymmetric

isdefined(Main, :pruned_old_LA) || @eval Main include("prune_old_LA.jl")

using Test, LinearAlgebra, Random

const TESTDIR = joinpath(dirname(pathof(LinearAlgebra)), "..", "test")
const TESTHELPERS = joinpath(TESTDIR, "testhelpers", "testhelpers.jl")
isdefined(Main, :LinearAlgebraTestHelpers) || Base.include(Main, TESTHELPERS)

using Main.LinearAlgebraTestHelpers.Quaternions
using Main.LinearAlgebraTestHelpers.DualNumbers
using Main.LinearAlgebraTestHelpers.SizedArrays
using Main.LinearAlgebraTestHelpers.ImmutableArrays
using Main.LinearAlgebraTestHelpers: COMPREHENSIVE

Random.seed!(1010)

# dense counterparts of Symmetric(A, uplo) and Hermitian(A, uplo), built without the wrappers
symdense(A, uplo) = uplo == :U ? triu(A) + transpose(triu(A, 1)) : tril(A) + transpose(tril(A, -1))
hermdense(A, uplo) = (uplo == :U ? triu(A, 1) + triu(A, 1)' : tril(A, -1) + tril(A, -1)') + Diagonal(real(diag(A)))

@testset "Pauli σ-matrices: $σ" for σ in map(Hermitian,
        Any[ [1 0; 0 1], [0 1; 1 0], [0 -im; im 0], [1 0; 0 -1] ])
    @test ishermitian(σ)
end

@testset "Two-dimensional Euler formula for Hermitian" begin
    @test cis(Hermitian([π 0; 0 π])) ≈ -I
end

@testset "Hermitian matrix exponential/log" begin
    A1 = randn(4,4) + im*randn(4,4)
    A2 = hermdense(A1, :U)
    @test exp(A2) ≈ exp(Hermitian(A1))
    @test cis(A2) ≈ cis(Hermitian(A1))
    @test log(A2) ≈ log(Hermitian(A1))
    A3 = A1 * A1' # posdef
    P3 = A3 + tril(A1, -1)
    @test exp(A3) ≈ exp(Hermitian(P3))
    @test cis(A3) ≈ cis(Hermitian(P3))
    @test log(A3) ≈ log(Hermitian(P3))

    A1 = randn(4,4)
    A3 = A1 * A1'
    P3 = A3 + tril(A1, -1)
    A4 = symdense(A1, :U)
    @test exp(A4) ≈ exp(Symmetric(A1))
    @test log(A3) ≈ log(Symmetric(P3))
    @test log(A3) ≈ log(Hermitian(P3))
end

@testset "dense matrix functions of a Hermitian matrix are Hermitian" begin
    A = ComplexF64[2 1+2im 3im; 1-2im -1 1+im; -3im 1-im 1]
    P = ComplexF64[4 1+im 0; 1-im 3 2im; 0 -2im 5] # positive definite
    for X in (sin(A), asin(A / 8), acosh(P + I), log(P), sincos(A)[1])
        @test ishermitian(X)
    end
end

@testset "Core functionality" begin
    n = 10
    @testset for eltya in (Float64, ComplexF64, BigFloat,
                           (@static COMPREHENSIVE ? (Float32, ComplexF32, Int) : ())...)
        # `a` is neither symmetric nor Hermitian, and has nonreal diagonal entries if complex,
        # so that the wrappers of `a` are compared with independently built dense matrices
        a = eltya == Int ? rand(1:7, n, n) : randn(eltya, n, n)
        asym   = symdense(a, :U)    # == Symmetric(a, :U), indefinite
        asymL  = symdense(a, :L)    # == Symmetric(a, :L)
        aherm  = hermdense(a, :U)   # == Hermitian(a, :U), indefinite
        ahermL = hermdense(a, :L)   # == Hermitian(a, :L)
        apos  = a' * a                 # Hermitian positive definite
        aposs = apos + transpose(apos) # Symmetric positive definite
        # parents of the positive definite wrappers, with `a` in the triangle that is not read
        ppos  = (U = apos + tril(a, -1), L = apos + triu(a, 1))
        pposs = (U = aposs + tril(a, -1), L = aposs + triu(a, 1))
        ε = εa = eps(abs(float(one(eltya))))

        x = randn(n)
        y = randn(n)
        b = randn(n,n)/2
        x = eltya == Int ? rand(1:7, n) : convert(Vector{eltya}, eltya <: Complex ? complex.(x, zeros(n)) : x)
        y = eltya == Int ? rand(1:7, n) : convert(Vector{eltya}, eltya <: Complex ? complex.(y, zeros(n)) : y)
        b = eltya == Int ? rand(1:7, n, n) : convert(Matrix{eltya}, eltya <: Complex ? complex.(b, zeros(n,n)) : b)
        @testset "basic ops" begin
            @testset "constructor" begin
                @test Symmetric(Symmetric(a, :U))     === Symmetric(a, :U)
                @test Hermitian(Hermitian(a, :U))     === Hermitian(a, :U)
                @test Symmetric(Symmetric(a, :U), :U) === Symmetric(a, :U)
                @test Hermitian(Hermitian(a, :U), :U) === Hermitian(a, :U)
                @test_throws ArgumentError Symmetric(Symmetric(a, :U), :L)
                @test_throws ArgumentError Hermitian(Hermitian(a, :U), :L)

                @test_throws ArgumentError Symmetric(a, :R)
                @test_throws ArgumentError Hermitian(a, :R)

                @test_throws MethodError Symmetric{eltya,typeof(a)}(a, :L)
                @test_throws MethodError Hermitian{eltya,typeof(a)}(a, :L)

                # mixed cases with Hermitian/Symmetric
                if eltya <: Real
                    @test Symmetric(Hermitian(a, :U))     === Symmetric(a, :U)
                    @test Hermitian(Symmetric(a, :U))     === Hermitian(a, :U)
                    @test Symmetric(Hermitian(a, :U), :U) === Symmetric(a, :U)
                    @test Hermitian(Symmetric(a, :U), :U) === Hermitian(a, :U)
                    @test_throws ArgumentError Symmetric(Hermitian(a, :U), :L)
                    @test_throws ArgumentError Hermitian(Symmetric(a, :U), :L)
                end
            end
            @testset "diag" begin
                D = Diagonal(x)
                DM = Matrix(D)
                B = diagm(-1 => x, 1 => x)
                for uplo in (:U, :L)
                    @test diag(Symmetric(D, uplo))::Vector == x
                    @test diag(Hermitian(D, uplo))::Vector == real(x)
                    @test isdiag(Symmetric(DM, uplo))
                    @test isdiag(Hermitian(DM, uplo))
                    @test !isdiag(Symmetric(B, uplo))
                    @test !isdiag(Hermitian(B, uplo))
                end
                for (uplo, S, H) in ((:U, asym, aherm), (:L, asymL, ahermL))
                    @test diag(Symmetric(a, uplo)) == diag(S)
                    @test diag(Hermitian(a, uplo)) == diag(H)
                end
            end
            @testset "similar" begin
                @test isa(similar(Symmetric(a)), Symmetric{eltya})
                @test isa(similar(Hermitian(a)), Hermitian{eltya})
                @test isa(similar(Symmetric(a), Int), Symmetric{Int})
                @test isa(similar(Hermitian(a), Int), Hermitian{Int})
                @test isa(similar(Symmetric(a), (3, 2)), Matrix{eltya})
                @test isa(similar(Hermitian(a), (3, 2)), Matrix{eltya})
                @test isa(similar(Symmetric(a), Int, (3, 2)), Matrix{Int})
                @test isa(similar(Hermitian(a), Int, (3, 2)), Matrix{Int})
            end

            @testset "Array/Matrix constructor from Symmetric/Hermitian" begin
                for (uplo, S, H) in ((:U, asym, aherm), (:L, asymL, ahermL))
                    @test S == Matrix(Symmetric(a, uplo)) == Array(Symmetric(a, uplo))
                    @test H == Matrix(Hermitian(a, uplo)) == Array(Hermitian(a, uplo))
                end
            end

            @testset "parent" begin
                @test a === parent(Symmetric(a))
                @test a === parent(Hermitian(a))
            end
            # Unary minus for Symmetric/Hermitian matrices
            @testset "Unary minus for Symmetric/Hermitian matrices" begin
                @test (-Symmetric(a))::typeof(Symmetric(a)) == -asym
                @test (-Hermitian(a))::typeof(Hermitian(a)) == -aherm
                @test (-Symmetric([true true; false false]))::Symmetric{Int,Matrix{Int}} == [-1 -1; -1 0]
                @test (-Hermitian([true false; true false]))::Hermitian{Int,Matrix{Int}} == [-1 0; 0 0]
            end

            @testset "Addition and subtraction for Symmetric/Hermitian matrices" begin
                for f in (+, -)
                    @test (f(Symmetric(a), Symmetric(pposs.U)))::typeof(Symmetric(a)) == f(asym, aposs)
                    @test (f(Hermitian(a), Hermitian(ppos.U)))::typeof(Hermitian(a)) == f(aherm, apos)
                    @test (f(Symmetric(real(a)), Hermitian(a)))::typeof(Hermitian(a)) == f(real(asym), aherm)
                    @test (f(Hermitian(a), Symmetric(real(a))))::typeof(Hermitian(a)) == f(aherm, real(asym))
                    @test (f(Symmetric(a), Hermitian(a))) == f(asym, aherm)
                    @test (f(Hermitian(a), Symmetric(a))) == f(aherm, asym)
                end
            end

            @testset "getindex and unsafe_getindex" begin
                @test Hermitian(a)[1, 1] == aherm[1, 1]
                @test Symmetric(a)[1, 1] == asym[1, 1]
                @test Hermitian(a)[2, 1] == aherm[2, 1]
                @test Symmetric(a)[2, 1] == asym[2, 1]
                @test Symmetric(a)[1:2, 1:2] == asym[1:2, 1:2]
                @test Hermitian(a)[1:2, 1:2] == aherm[1:2, 1:2]
            end

            @testset "conversion" begin
                @test Symmetric(a) == convert(Symmetric, Symmetric(a))
                if eltya <: Real
                    typs = [Float16,Float32,Float64]
                    for typ in typs
                        @test convert(Matrix{typ}, asym) == convert(Symmetric{typ,Matrix{typ}}, Symmetric(a))
                    end
                end
                if eltya <: Complex
                    typs = [ComplexF32,ComplexF64]
                    for typ in typs
                        @test convert(Matrix{typ}, asym) == convert(Symmetric{typ,Matrix{typ}}, Symmetric(a))
                        @test convert(Matrix{typ}, aherm) == convert(Hermitian{typ,Matrix{typ}}, Hermitian(a))
                    end
                end
                @test Symmetric{eltya, Matrix{eltya}}(Symmetric(a, :U)) === Symmetric(a, :U)
                @test Hermitian{eltya, Matrix{eltya}}(Hermitian(a, :U)) === Hermitian(a, :U)
            end

            @testset "issymmetric, ishermitian" begin
                @test issymmetric(Symmetric(a))
                @test ishermitian(Hermitian(a))
                if eltya <: Real
                    @test ishermitian(Symmetric(a))
                    @test issymmetric(Hermitian(a))
                elseif eltya <: Complex
                    # test that zero imaginary component is
                    # handled properly
                    @test ishermitian(Symmetric(b + b'))
                end
            end

            @testset "tril/triu" begin
                for (op, validks) in (
                        (triu, (-n + 1):(n + 1)),
                        (tril, (-n - 1):(n - 1)) )
                    for di in validks, (uplo, S, H) in ((:U, asym, aherm), (:L, asymL, ahermL))
                        @test op(Symmetric(a, uplo), di) == op(S, di)
                        @test op(Hermitian(a, uplo), di) == op(H, di)
                    end
                end
            end

            @testset "transpose, adjoint" begin
                S = Symmetric(a)
                H = Hermitian(a)
                @test transpose(S) === S == asym
                @test adjoint(H) === H == aherm
                if eltya <: Real
                    @test adjoint(S) === S == asym
                    @test  transpose(H) === H == aherm
                else
                    @test adjoint(S) == Symmetric(conj(a)) == adjoint(asym)
                    @test transpose(H) == Hermitian(conj(a)) == transpose(aherm)
                end
                @test copy(adjoint(H)) == aherm
                @test copy(transpose(S)) == asym
            end

            @testset "real, imag" begin
                S = Symmetric(a)
                H = Hermitian(a)
                @test issymmetric(real(S))
                @test ishermitian(real(H))
                @test real(S) == real(asym)
                @test real(H) == real(aherm)
                if eltya <: Real
                    @test real(S) === S == asym
                    @test real(H) === H == aherm
                elseif eltya <: Complex
                    @test issymmetric(imag(S))
                    @test !ishermitian(imag(H))
                    @test imag(S) == imag(asym)
                    @test imag(H) == imag(aherm)
                end
            end

        end

        @testset "linalg unary ops" begin
            @testset "tr" begin
                @test tr(asym) ≈ tr(Symmetric(a))
                @test tr(aherm) ≈ tr(Hermitian(a))
            end

            @testset "isposdef[!]" begin
                @test isposdef(Symmetric(a))       == isposdef(asym)
                @test isposdef(Symmetric(pposs.U)) == isposdef(aposs) == true
                @test isposdef(Hermitian(a))       == isposdef(aherm)
                @test isposdef(Hermitian(ppos.U))  == isposdef(apos) == true
                if eltya != Int #chol! won't work with Int
                    @test isposdef!(Symmetric(copy(a)))       == isposdef(asym)
                    @test isposdef!(Symmetric(copy(pposs.U))) == isposdef(aposs) == true
                    @test isposdef!(Hermitian(copy(a)))       == isposdef(aherm)
                    @test isposdef!(Hermitian(copy(ppos.U)))  == isposdef(apos) == true
                end
            end

            @testset "$f" for f in (det, logdet, logabsdet)
                for (uplo, S, H) in ((:U, asym, aherm), (:L, asymL, ahermL))
                    @test all(f(apos)  .≈ f(Hermitian(ppos[uplo], uplo)))
                    @test all(f(aposs) .≈ f(Symmetric(pposs[uplo], uplo)))
                    if f != logdet
                        @test all(f(H) .≈ f(Hermitian(a, uplo)))
                        @test all(f(S) .≈ f(Symmetric(a, uplo)))
                    end
                end
            end

            @testset "inversion" begin
                for (uplo, S, H) in ((:U, asym, aherm), (:L, asymL, ahermL))
                    @test inv(Symmetric(a, uplo))::Symmetric ≈ inv(S)
                    @test inv(Hermitian(a, uplo))::Hermitian ≈ inv(H)
                end
                if eltya <: LinearAlgebra.BlasComplex
                    @testset "inverse edge case with complex Hermitian" begin
                        # Hermitian matrix, where inv(lu(A)) generates non-real diagonal elements
                        for T in (ComplexF32, ComplexF64)
                            # data should have nonvanishing imaginary parts on the diagonal
                            M = T[0.279982+0.988074im  0.770011+0.870555im
                                    0.138001+0.889728im  0.177242+0.701413im]
                            H = Hermitian(M)
                            A = Matrix(H)
                            @test inv(H) ≈ inv(A)
                            @test ishermitian(Matrix(inv(H)))
                        end
                    end
                end
                if eltya <: AbstractFloat
                @testset "inv should error with NaNs/Infs" begin
                    h = Hermitian(fill(eltya(NaN), 2, 2))
                    @test_throws ArgumentError inv(h)
                    s = Symmetric(fill(eltya(NaN), 2, 2))
                    @test_throws ArgumentError inv(s)
                end
                end
            end

            # Revisit when implemented in julia
            if eltya != BigFloat
                @testset "cond" begin
                    if eltya <: Real #svdvals! has no method for Symmetric{Complex}
                        @test cond(Symmetric(a)) ≈ cond(asym)
                    end
                    @test cond(Hermitian(a)) ≈ cond(aherm)
                end

                @testset "symmetric eigendecomposition" begin
                    if eltya <: Real # the eigenvalues are only real and ordered for Hermitian matrices
                        d, v = eigen(asym)
                        @test asym*v[:,1] ≈ d[1]*v[:,1]
                        @test v*Diagonal(d)*transpose(v) ≈ asym
                        @test isequal(eigvals(asym[1]), eigvals(asym[1:1,1:1])[1])
                        @test abs.(eigen(Symmetric(a), 1:2).vectors'v[:, 1:2]) ≈ Matrix(I, 2, 2)
                        @test abs.(eigen(Symmetric(a), d[1] - 1, (d[2] + d[3])/2).vectors'v[:, 1:2]) ≈ Matrix(I, 2, 2)
                        @test eigvals(Symmetric(a), 1:2) ≈ d[1:2]
                        @test eigvals(Symmetric(a), sortby = x -> -x) ≈ eigvals(eigen(Symmetric(a), sortby = x -> -x))
                        @test eigvals(Symmetric(a), d[1] - 1, (d[2] + d[3])/2) ≈ d[1:2]
                        # eigen doesn't support Symmetric{Complex}
                        @test Matrix(eigen(Symmetric(a))) ≈ asym
                        @test eigvecs(Symmetric(a)) ≈ eigvecs(asym)
                    end

                    d, v = eigen(aherm)
                    @test aherm*v[:,1] ≈ d[1]*v[:,1]
                    @test v*Diagonal(d)*v' ≈ aherm
                    # eigenvalues of a complex matrix are complex unless it's wrapped in Hermitian (#974)
                    @test eltype(d) == float(eltya)
                    @test d ≈ eigvals(Hermitian(a))
                    d = real(d)
                    @test isequal(eigvals(aherm[1]), eigvals(aherm[1:1,1:1])[1])
                    @test abs.(eigen(Hermitian(a), 1:2).vectors'v[:, 1:2]) ≈ Matrix(I, 2, 2)
                    @test abs.(eigen(Hermitian(a), d[1] - 1, (d[2] + d[3])/2).vectors'v[:, 1:2]) ≈ Matrix(I, 2, 2)
                    @test eigvals(Hermitian(a), 1:2) ≈ d[1:2]
                    @test eigvals(Hermitian(a), sortby = x -> -x) ≈ eigvals(eigen(Hermitian(a), sortby = x -> -x))
                    @test eigvals(Hermitian(a), d[1] - 1, (d[2] + d[3])/2) ≈ d[1:2]
                    @test Matrix(eigen(Hermitian(a))) ≈ aherm
                    @test eigvecs(Hermitian(a)) ≈ eigvecs(aherm)

                    # relation to svdvals
                    if eltya <: Real #svdvals! has no method for Symmetric{Complex}
                        @test sum(sort(abs.(eigvals(Symmetric(a))))) == sum(sort(svdvals(Symmetric(a))))
                    end
                    @test sum(sort(abs.(eigvals(Hermitian(a))))) == sum(sort(svdvals(Hermitian(a))))
                end

                @testset "rank" begin
                    let A = a[:,1:5]*a[:,1:5]'
                        # Make sure A is Hermitian even in the presence of rounding error
                        # xianyi/OpenBLAS#729
                        A = (A + A') / 2
                        @test rank(A) == rank(Hermitian(A + tril(a, -1)))
                    end
                end

                @testset "pow" begin
                    # Integer power
                    @test asym^2   ≈ (Symmetric(a)^2)::Symmetric
                    @test asym^-2  ≈ (Symmetric(a)^-2)::Symmetric
                    @test aposs^2  ≈ (Symmetric(pposs.U)^2)::Symmetric
                    @test aherm^2  ≈ (Hermitian(a)^2)::Hermitian
                    @test aherm^-2 ≈ (Hermitian(a)^-2)::Hermitian
                    @test apos^2   ≈ (Hermitian(ppos.U)^2)::Hermitian
                    # integer floating point power
                    @test asym^2.0   ≈ (Symmetric(a)^2.0)::Symmetric
                    @test asym^-2.0  ≈ (Symmetric(a)^-2.0)::Symmetric
                    @test aposs^2.0  ≈ (Symmetric(pposs.U)^2.0)::Symmetric
                    @test aherm^2.0  ≈ (Hermitian(a)^2.0)::Hermitian
                    @test aherm^-2.0 ≈ (Hermitian(a)^-2.0)::Hermitian
                    @test apos^2.0   ≈ (Hermitian(ppos.U)^2.0)::Hermitian
                    # non-integer floating point power
                    @test asym^2.5   ≈ (Symmetric(a)^2.5)::Symmetric
                    @test asym^-2.5  ≈ (Symmetric(a)^-2.5)::Symmetric
                    @test aposs^2.5  ≈ (Symmetric(pposs.U)^2.5)::Symmetric
                    @test aherm^2.5  ≈ (Hermitian(a)^2.5)
                    @test aherm^-2.5 ≈ (Hermitian(a)^-2.5)
                    @test apos^2.5   ≈ (Hermitian(ppos.U)^2.5)::Hermitian
                end
            end
        end

        @testset "linalg binary ops" begin
            @testset "mat * vec" begin
                @test Symmetric(a) * x + y ≈ asym * x + y
                # testing fallbacks for transpose-vector * transpose(SymHerm)
                xadj = transpose(x)
                @test xadj * transpose(Symmetric(a)) ≈ xadj * asym
                @test x' * Symmetric(a) ≈ x' * asym

                @test Hermitian(a) * x + y ≈ aherm * x + y
                # testing fallbacks for adjoint-vector * SymHerm'
                xadj = x'
                @test x' * Hermitian(a) ≈ x' * aherm
                @test xadj * Hermitian(a)' ≈ xadj * aherm
            end

            @testset "mat * mat" begin
                C = zeros(eltya,n,n)
                @test Hermitian(a) * a ≈ aherm * a
                @test a * Hermitian(a) ≈ a * aherm
                # rectangular multiplication
                @test [a; a] * Hermitian(a) ≈ [a; a] * aherm
                @test Hermitian(a) * [a a] ≈ aherm * [a a]
                @test Hermitian(a) * Hermitian(a) ≈ aherm * aherm
                @test_throws DimensionMismatch Hermitian(a) * Vector{eltya}(undef, n + 1)
                mul!(C, a, Hermitian(a))
                @test C ≈ a*aherm

                @test Symmetric(a) * Symmetric(a) ≈ asym * asym
                @test Symmetric(a) * a ≈ asym * a
                @test a * Symmetric(a) ≈ a * asym
                # rectangular multiplication
                @test Symmetric(a) * [a a] ≈ asym * [a a]
                @test [a; a] * Symmetric(a) ≈ [a; a] * asym
                @test_throws DimensionMismatch Symmetric(a) * Vector{eltya}(undef, n + 1)
                mul!(C, a, Symmetric(a))
                @test C ≈ a*asym

                tri_b = UpperTriangular(triu(b))
                @test Array(transpose(Hermitian(a)) * tri_b) ≈ transpose(aherm) * Array(tri_b)
                @test Array(tri_b * transpose(Hermitian(a))) ≈ Array(tri_b) * transpose(aherm)
                @test Array(Hermitian(a)' * tri_b) ≈ aherm' * Array(tri_b)
                @test Array(tri_b * Hermitian(a)') ≈ Array(tri_b) * aherm'

                @test Array(transpose(Symmetric(a)) * tri_b) ≈ transpose(asym) * Array(tri_b)
                @test Array(tri_b * transpose(Symmetric(a))) ≈ Array(tri_b) * transpose(asym)
                @test Array(Symmetric(a)' * tri_b) ≈ asym' * Array(tri_b)
                @test Array(tri_b * Symmetric(a)') ≈ Array(tri_b) * asym'
            end
            @testset "solver" begin
                @test Hermitian(a)\x ≈ aherm\x
                @test Hermitian(a)\b ≈ aherm\b
                @test Symmetric(a)\x ≈ asym\x
                @test Symmetric(a)\b ≈ asym\b
                @test Hermitian(Diagonal(a))\x ≈ Diagonal(aherm)\x
                @test Hermitian(Matrix(Diagonal(a)))\b ≈ Diagonal(aherm)\b
                @test Symmetric(Diagonal(a))\x ≈ Diagonal(asym)\x
                @test Symmetric(Matrix(Diagonal(a)))\b ≈ Diagonal(asym)\b
            end
        end
        @testset "generalized dot product" begin
            for (uplo, S, H) in ((:U, asym, aherm), (:L, asymL, ahermL))
                @test dot(x, Hermitian(a, uplo), y) ≈ dot(x, Hermitian(a, uplo) * y) ≈ dot(x, H, y)
                @test dot(x, Hermitian(a, uplo), x) ≈ dot(x, Hermitian(a, uplo) * x) ≈ dot(x, H, x)
                if eltya <: Real
                    @test dot(x, Symmetric(a, uplo), y) ≈ dot(x, Symmetric(a, uplo) * y) ≈ dot(x, S, y)
                    @test dot(x, Symmetric(a, uplo), x) ≈ dot(x, Symmetric(a, uplo) * x) ≈ dot(x, S, x)
                end
            end
            @test dot(x, Hermitian(Diagonal(a)), y) ≈ dot(x, Hermitian(Diagonal(a)) * y) ≈ dot(x, Diagonal(aherm), y)
            @test dot(x, Hermitian(Diagonal(a)), x) ≈ dot(x, Hermitian(Diagonal(a)) * x) ≈ dot(x, Diagonal(aherm), x)
        end

        @testset "dot product of symmetric and Hermitian matrices" begin
            for (mtype, msymau, msymal) in ((Symmetric, asym, asymL), (Hermitian, aherm, ahermL))
                symau = mtype(a, :U)
                symal = mtype(a, :L)
                @test_throws DimensionMismatch dot(symau, mtype(zeros(eltya, n-1, n-1)))
                for eltyc in (Float32, Float64, ComplexF32, ComplexF64, BigFloat, Int)
                    c = eltyc == Int ? rand(1:7, n, n) : randn(eltyc, n, n)
                    symcu = mtype(c, :U)
                    symcl = mtype(c, :L)
                    msymcu = Matrix(symcu)
                    msymcl = Matrix(symcl)
                    @test dot(symau, symcu) ≈ dot(msymau, msymcu)
                    @test dot(symau, symcl) ≈ dot(msymau, msymcl)
                    @test dot(symal, symcu) ≈ dot(msymal, msymcu)
                    @test dot(symal, symcl) ≈ dot(msymal, msymcl)
                end

                # block matrices
                blockm = [eltya == Int ? rand(1:7, 3, 3) : convert(Matrix{eltya}, eltya <: Complex ? complex.(randn(3, 3)/2, randn(3, 3)/2) : randn(3, 3)/2) for _ in 1:3, _ in 1:3]
                symblockmu = mtype(blockm, :U)
                symblockml = mtype(blockm, :L)
                msymblockmu = Matrix(symblockmu)
                msymblockml = Matrix(symblockml)
                @test dot(symblockmu, symblockmu) ≈ dot(msymblockmu, msymblockmu)
                @test dot(symblockmu, symblockml) ≈ dot(msymblockmu, msymblockml)
                @test dot(symblockml, symblockmu) ≈ dot(msymblockml, msymblockmu)
                @test dot(symblockml, symblockml) ≈ dot(msymblockml, msymblockml)

                # empty matrices
                @test dot(mtype(ComplexF64[;;], :U), mtype(Float64[;;], :U)) === zero(mtype == Hermitian ? Float64 : ComplexF64)
                @test dot(mtype(ComplexF64[;;], :L), mtype(Float64[;;], :L)) === zero(mtype == Hermitian ? Float64 : ComplexF64)
            end
            # issue 1453
            A = Symmetric(Int8[-1 1; 2 127])
            B = Symmetric(Int8[127 -1; 126 0])
            @test dot(A, B) == dot(Matrix(A), Matrix(B))
        end

        @testset "kronecker product of symmetric and Hermitian matrices" begin
            for (mtype, msymau, msymal) in ((Symmetric, asym, asymL), (Hermitian, aherm, ahermL))
                symau = mtype(a, :U)
                symal = mtype(a, :L)
                for eltyc in (Float32, Float64, ComplexF32, ComplexF64, BigFloat, Int)
                    c = eltyc == Int ? rand(1:7, n, n) : randn(eltyc, n, n)
                    symcu = mtype(c, :U)
                    symcl = mtype(c, :L)
                    msymcu = Matrix(symcu)
                    msymcl = Matrix(symcl)
                    @test kron(symau, symcu) ≈ kron(msymau, msymcu)
                    @test kron(symau, symcl) ≈ kron(msymau, msymcl)
                    @test kron(symal, symcu) ≈ kron(msymal, msymcu)
                    @test kron(symal, symcl) ≈ kron(msymal, msymcl)
                end
            end
        end
    end
end

@testset "non-isbits algebra" begin
    for ST in (Symmetric, Hermitian), uplo in (:L, :U)
        M = Matrix{Complex{BigFloat}}(undef,2,2)
        M[1,1] = rand()
        M[2,2] = rand()
        M[1+(uplo==:L), 1+(uplo==:U)] = rand(ComplexF64)
        S = ST(M, uplo)
        MS = Matrix(S)
        @test real(S) == real(MS)
        @test imag(S) == imag(MS)
        @test conj(S) == conj(MS)
        @test conj!(copy(S)) == conj(MS)
        @test -S == -MS
        @test S + S == MS + MS
        @test S - S == MS - MS
        @test S*2 == 2*S == 2*MS
        @test S/2 == MS/2
        @test kron(S,S) == kron(MS,MS)
    end
    @testset "mixed uplo" begin
        Mu = Matrix{Complex{BigFloat}}(undef,2,2)
        Mu[1,1] = Mu[2,2] = 3
        Mu[1,2] = 2 + 3im
        Ml = Matrix{Complex{BigFloat}}(undef,2,2)
        Ml[1,1] = Ml[2,2] = 4
        Ml[2,1] = 4 + 5im
        for ST in (Symmetric, Hermitian)
            Su = ST(Mu, :U)
            MSu = Matrix(Su)
            Sl = ST(Ml, :L)
            MSl = Matrix(Sl)
            @test Su + Sl == Sl + Su == MSu + MSl
            @test Su - Sl == -(Sl - Su) == MSu - MSl
            @test kron(Su,Sl) == kron(MSu,MSl)
            @test kron(Sl,Su) == kron(MSl,MSu)
        end
    end
    @testset "non-strided" begin
        @testset "diagonal" begin
            for ST1 in (Symmetric, Hermitian), uplo1 in (:L, :U)
                m = ST1(Matrix{BigFloat}(undef,2,2), uplo1)
                m.data[1,1] = 1
                m.data[2,2] = 3
                m.data[1+(uplo1==:L), 1+(uplo1==:U)] = 2
                A = Array(m)
                for ST2 in (Symmetric, Hermitian), uplo2 in (:L, :U)
                    id = ST2(I(2), uplo2)
                    @test m + id == id + m == A + id
                end
            end
        end
        @testset "unit triangular" begin
            for ST1 in (Symmetric, Hermitian), uplo1 in (:L, :U)
                H1 = ST1(UnitUpperTriangular(big.(rand(Int8,4,4))), uplo1)
                M1 = Matrix(H1)
                for ST2 in (Symmetric, Hermitian), uplo2 in (:L, :U)
                    H2 = ST2(UnitUpperTriangular(big.(rand(Int8,4,4))), uplo2)
                    @test H1 + H2 == M1 + Matrix(H2)
                end
            end
        end
    end
end

@testset "Reverse operation on Symmetric" begin
    for uplo in (:U, :L)
        A = Symmetric(randn(5, 5), uplo)
        @test reverse(A, dims=1) == reverse(Matrix(A), dims=1)
        @test reverse(A, dims=2) == reverse(Matrix(A), dims=2)
        @test reverse(A)::Symmetric == reverse(Matrix(A))
    end
end

@testset "Reverse operation on Hermitian" begin
    for uplo in (:U, :L)
        A = Hermitian(randn(ComplexF64, 5, 5), uplo)
        @test reverse(A, dims=1) == reverse(Matrix(A), dims=1)
        @test reverse(A, dims=2) == reverse(Matrix(A), dims=2)
        @test reverse(A)::Hermitian == reverse(Matrix(A))
    end
end


# bug identified in PR #52318: dot products of quaternionic Hermitian matrices,
# or any number type where conj(a)*conj(b) ≠ conj(a*b):
@testset "dot Hermitian quaternion" begin
    A, B = [(randn(Quaternion{Float64},4,4)) |> t -> t + t' for i in 1:2]
    @test A == Hermitian(A) && B == Hermitian(B)
    @test dot(A, B) ≈ dot(Hermitian(A), Hermitian(B))
    A, B = [(randn(Quaternion{Float64},4,4)) |> t -> t + transpose(t) for i in 1:2]
    @test A == Symmetric(A) && B == Symmetric(B)
    @test dot(A, B) ≈ dot(Symmetric(A), Symmetric(B))
    A = randn(Quaternion{Float64}, 4, 4)
    x = randn(Quaternion{Float64}, 4)
    y = randn(Quaternion{Float64}, 4)
    for t in (Symmetric, Hermitian), uplo in (:U, :L)
        M = t(A, uplo)
        N = Matrix(M)
        @test dot(x, M, y) ≈ dot(x, M*y) ≈ dot(x, N, y)
    end
end

# let's make sure the analogous bug will not show up with kronecker products
@testset "kron Hermitian quaternion #52318" begin
    A, B = [Quaternion.(randn(3,3), randn(3, 3), randn(3, 3), randn(3,3)) |> t -> t + t' for i in 1:2]
    @test A == Hermitian(A) && B == Hermitian(B)
    @test kron(A, B) ≈ kron(Hermitian(A), Hermitian(B))
    A, B = [Quaternion.(randn(3,3), randn(3, 3), randn(3, 3), randn(3,3)) |> t -> t + transpose(t) for i in 1:2]
    @test A == Symmetric(A) && B == Symmetric(B)
    @test kron(A, B) ≈ kron(Symmetric(A), Symmetric(B))
end

@testset "kron with symmetric/hermitian matrices of matrices" begin
    M = fill(ones(2,2), 2, 2)
    for W in (Symmetric, Hermitian)
        for (t1, t2) in ((W(M, :U), W(M, :U)), (W(M, :U), W(M, :L)), (W(M, :L), W(M, :L)))
            @test kron(t1, t2) ≈ kron(Matrix(t1), Matrix(t2))
        end
    end
end

@testset "3-arg dot with Symmetric/Hermitian matrix of matrices" begin
    for m in (Symmetric([randn(ComplexF64, 2, 2) for i in 1:2, j in 1:2]),
                Symmetric([randn(ComplexF64, 2, 2) for i in 1:2, j in 1:2], :L),
                Hermitian([randn(ComplexF64, 2, 2) for i in 1:2, j in 1:2]),
                Hermitian([randn(ComplexF64, 2, 2) for i in 1:2, j in 1:2], :L)
            )
        x = [randn(ComplexF64, 2) for i in 1:2]
        y = [randn(ComplexF64, 2) for i in 1:2]
        @test dot(x, m, y) ≈ dot(x, m*y) ≈ dot(x, Matrix(m), y)
    end
end

#Issue #7647: test xsyevr, xheevr, xstevr drivers.
@testset "Eigenvalues in interval for $(typeof(Mi7647))" for Mi7647 in
        (Symmetric(diagm(0 => 1.0:3.0)),
         Hermitian(diagm(0 => 1.0:3.0)),
         Hermitian(diagm(0 => complex(1.0:3.0))),
         SymTridiagonal([1.0:3.0;], zeros(2)))
    @test eigmin(Mi7647)  == eigvals(Mi7647, 0.5, 1.5)[1] == 1.0
    @test eigmax(Mi7647)  == eigvals(Mi7647, 2.5, 3.5)[1] == 3.0
    @test eigvals(Mi7647) == eigvals(Mi7647, 0.5, 3.5) == [1.0:3.0;]
end

@testset "Hermitian wrapper ignores imaginary parts on diagonal" begin
    A = [1.0+im 2.0; 2.0 0.0]
    @test !ishermitian(A)
    @test Hermitian(A)[1,1] == 1
end

@testset "Issue #7933" begin
    A7933 = [1 2; 3 4]
    B7933 = copy(A7933)
    C7933 = Matrix(Symmetric(A7933))
    @test A7933 == B7933
end

@testset "Issues #8057 and #8058. f=$f, A=$A" for f in
        (eigen, eigvals),
            A in (Symmetric([0 1; 1 0]), Hermitian([0 im; -im 0]))
    @test_throws ArgumentError f(A, 3, 2)
    @test_throws ArgumentError f(A, 1:4)
end

@testset "Ignore imaginary part of Hermitian diagonal" begin
    A = [1.0+im 2.0; 2.0 0.0]
    @test !ishermitian(A)
    @test diag(Hermitian(A)) == real(diag(A))
end

@testset "Issue #17780" begin
    a = randn(2,2)
    a = a'a
    b = complex.(a,a)
    c = Symmetric(b)
    @test conj(c) == conj(Array(c))
    cc = copy(c)
    @test conj!(c) == conj(Array(cc))
    c = Hermitian(b + b')
    @test conj(c) == conj(Array(c))
    cc = copy(c)
    @test conj!(c) == conj(Array(cc))
end

@testset "Issue # 19225" begin
    X = [1 -1; -1 1]
    for T in (Symmetric, Hermitian)
        Y = T(copy(X))
        _Y = similar(Y)
        copyto!(_Y, Y)
        @test _Y == Y

        W = T(copy(X), :L)
        copyto!(W, Y)
        @test W.data == Y.data
        @test W.uplo != Y.uplo

        W[1,1] = 4
        @test W == T([4 -1; -1 1])
        @test_throws ArgumentError (W[1,2] = 2)
        if T == Hermitian
            @test_throws ArgumentError (W[2,2] = 3+4im)
        end

        @test Y + I == T([2 -1; -1 2])
        @test Y - I == T([0 -1; -1 0])
        @test Y * I == Y

        @test Y .+ 1 == T([2 0; 0 2])
        @test Y .- 1 == T([0 -2; -2 0])
        @test Y * 2 == T([2 -2; -2 2])
        @test Y / 1 == Y

        @test T([true false; false true]) .+ true == T([2 1; 1 2])
    end
end

@testset "Issue #21981" begin
    B = complex(rand(4,4))
    B[4,1] += 1im;
    @test ishermitian(Symmetric(B, :U))
    @test issymmetric(Hermitian(B, :U))
    B[4,1]  = real(B[4,1])
    B[1,4] += 1im
    @test ishermitian(Symmetric(B, :L))
    @test issymmetric(Hermitian(B, :L))
end

@testset "$HS solver with $RHS RHS - $T" for HS in (Hermitian, Symmetric),
        RHS in (Symmetric, Diagonal, UpperTriangular,
                (@static COMPREHENSIVE ? (Hermitian, LowerTriangular) : ())...),
        T   in (Float64, ComplexF64)
    R = rand(T, 10, 10)
    D = R'R + tril(R, -1)
    A = HS(D)
    B = RHS(D)
    @test A\B ≈ (HS == Symmetric ? symdense(D, :U) : hermdense(D, :U))\Matrix(B)
end

@testset "inversion of Hilbert matrix" begin
    for T in (Float64, ComplexF64)
        H = T[1/(i + j - 1) for i in 1:8, j in 1:8]
        @test norm(inv(Symmetric(H))*(H*fill(1., 8)) .- 1) ≈ 0 atol = 1e-5
        @test norm(inv(Hermitian(H))*(H*fill(1., 8)) .- 1) ≈ 0 atol = 1e-5
    end
end

@testset "Conversion to AbstractArray" begin
    # tests corresponding to #34995
    immutablemat = ImmutableArray([1 2 3; 4 5 6; 7 8 9])
    for SymType in (Symmetric, Hermitian)
        S = Float64
        symmat = SymType(immutablemat)
        @test convert(AbstractArray{S}, symmat).data isa ImmutableArray{S}
        @test convert(AbstractMatrix{S}, symmat).data isa ImmutableArray{S}
        @test AbstractArray{S}(symmat).data isa ImmutableArray{S}
        @test AbstractMatrix{S}(symmat).data isa ImmutableArray{S}
        @test convert(AbstractArray{S}, symmat) == symmat
        @test convert(AbstractMatrix{S}, symmat) == symmat
    end
end


@testset "#24572: eltype(A::HermOrSym) === eltype(parent(A))" begin
    A = rand(Float32, 3, 3)
    @test_throws TypeError Symmetric{Float64,Matrix{Float32}}(A, 'U')
    @test_throws TypeError Hermitian{Float64,Matrix{Float32}}(A, 'U')
end

@testset "fill[stored]!" begin
    for uplo in (:U, :L)
        # Hermitian
        A = Hermitian(fill(1.0+0im, 2, 2), uplo)
        @test fill!(A, 2) == fill(2, 2, 2)
        @test A.data == (uplo === :U ? [2 2; 1.0+0im 2] : [2 1.0+0im; 2 2])
        @test_throws ArgumentError fill!(A, 2+im)

        # Symmetric
        A = Symmetric(fill(1.0+im, 2, 2), uplo)
        @test fill!(A, 2) == fill(2, 2, 2)
        @test A.data == (uplo === :U ? [2 2; 1.0+im 2] : [2 1.0+im; 2 2])
    end
end

@testset "#25625 recursive transposition" begin
    A = Matrix{Matrix{Int}}(undef, 2, 2)
    A[1,1] = [1 2; 2 3]
    A[1,2] = [4 5 6; 7 8 9]
    A[2,1] = [4 7; 5 8; 6 9]
    A[2,2] = [1 2; 3 4]
    for uplo in (:U, :L)
        S = Symmetric(A, uplo)
        @test S[1,1] == A[1,1]
        @test S[1,2] == transpose(S[2,1]) == A[1,2]
        @test S[2,2] == Symmetric(A[2,2], uplo)
        @test S == transpose(S) == Matrix(S) == Matrix(transpose(S)) == transpose(Matrix(S))
    end

    B = Matrix{Matrix{Complex{Int}}}(undef, 2, 2)
    B[1,1] = [1 2+im; 2-im 3]
    B[1,2] = [4 5+1im 6-2im; 7+3im 8-4im 9+5im]
    B[2,1] = [4 7-3im; 5-1im 8+4im; 6+2im 9-5im]
    B[2,2] = [1+1im 2+2im; 3-3im 4-2im]
    for uplo in (:U, :L)
        H = Hermitian(B, uplo)
        @test H[1,1] == Hermitian(B[1,1], uplo)
        @test H[1,2] == adjoint(H[2,1]) == B[1,2]
        @test H[2,1] == adjoint(H[1,2]) == B[2,1]
        @test H[2,2] == Hermitian(B[2,2], uplo)
        @test H == adjoint(H) == Matrix(H) == Matrix(adjoint(H)) == adjoint(Matrix(H))
    end
end

@testset "getindex of diagonal element (#25972)" begin
    A = rand(ComplexF64, 2, 2)
    @test Hermitian(A, :U)[1,1] == Hermitian(A, :L)[1,1] == real(A[1,1])
end

@testset "issue #29392: SymOrHerm scaled with Number" begin
    R = rand(Float64, 2, 2); C = rand(ComplexF64, 2, 2)
    # Symmetric * Real, Real * Symmetric
    A = Symmetric(R); x = 2.0
    @test (A * x)::Symmetric == (x * A)::Symmetric
    A = Symmetric(C); x = 2.0
    @test (A * x)::Symmetric == (x * A)::Symmetric
    # Symmetric * Complex, Complex * Symmetrics
    A = Symmetric(R); x = 2.0im
    @test (A * x)::Symmetric == (x * A)::Symmetric
    A = Symmetric(C); x = 2.0im
    @test (A * x)::Symmetric == (x * A)::Symmetric
    # Hermitian * Real, Real * Hermitian
    A = Hermitian(R); x = 2.0
    @test (A * x)::Hermitian == (x * A)::Hermitian
    A = Hermitian(C); x = 2.0
    @test (A * x)::Hermitian == (x * A)::Hermitian
    # Hermitian * Complex, Complex * Hermitian
    A = Hermitian(R); x = 2.0im
    @test (A * x)::Matrix == (x * A)::Matrix
    A = Hermitian(C); x = 2.0im
    @test (A * x)::Matrix == (x * A)::Matrix
    # Symmetric / Real
    A = Symmetric(R); x = 2.0
    @test (A / x)::Symmetric == Matrix(A) / x
    A = Symmetric(C); x = 2.0
    @test (A / x)::Symmetric == Matrix(A) / x
    # Symmetric / Complex
    A = Symmetric(R); x = 2.0im
    @test (A / x)::Symmetric == Matrix(A) / x
    A = Symmetric(C); x = 2.0im
    @test (A / x)::Symmetric == Matrix(A) / x
    # Hermitian / Real
    A = Hermitian(R); x = 2.0
    @test (A / x)::Hermitian == Matrix(A) / x
    A = Hermitian(C); x = 2.0
    @test (A / x)::Hermitian == Matrix(A) / x
    # Hermitian / Complex
    A = Hermitian(R); x = 2.0im
    @test (A / x)::Matrix == Matrix(A) / x
    A = Hermitian(C); x = 2.0im
    @test (A / x)::Matrix == Matrix(A) / x
end

@testset "issue #30814: Symmetric of Hermitian if diag is not real" begin
    A = [1 2; 3 4] * (1 + im)
    B = Hermitian(A)
    @test_throws ArgumentError Symmetric(B) == Symmetric(Matrix(B))
    A[1,1] = 1; A[2,2] = 4
    @test Symmetric(B) == Symmetric(Matrix(B))
end

@testset "issue #32079: det for singular Symmetric matrix" begin
    A = ones(Float64, 3, 3)
    @test det(Symmetric(A))::Float64 == det(A) == 0.0
    @test det(Hermitian(A))::Float64 == det(A) == 0.0
    A = ones(ComplexF64, 3, 3)
    @test det(Symmetric(A))::ComplexF64 == det(A) == 0.0
    @test det(Hermitian(A))::Float64 == det(A) == 0.0
end

@testset "issue #1437: inverse of Symmetric|Hermitian{<:Any,<:Diagonal} returns of Symmetric|Hermitian{<:Any,<:Diagonal}" begin
    Dreal    = Diagonal(randn(3))
    Dcomplex = Diagonal(randn(ComplexF64, 3))
    # without wrapper
    invDreal = inv(Dreal)
    invDcomplex = inv(real(Dcomplex)) # because Hermitian implies a real diagonal
    # with wrapper
    SDreal = Symmetric(Dreal)
    HDcomplex = Hermitian(Dcomplex)
    @test inv(SDreal)::Symmetric{Float64,typeof(Dreal)} ≈ invDreal
    @test inv(HDcomplex)::Hermitian{Float64,typeof(Dreal)} ≈ invDcomplex
    Dcomplex[2,2] = 0
    @test_throws SingularException inv(HDcomplex)
end

@testset "symmetric()/hermitian() for Numbers" begin
    @test LinearAlgebra.symmetric(1) == LinearAlgebra.symmetric(1, :U) == 1
    @test LinearAlgebra.symmetric_type(Int) == Int
    @test LinearAlgebra.hermitian(1) == LinearAlgebra.hermitian(1, :U) == 1
    @test LinearAlgebra.hermitian_type(Int) == Int
end

@testset "sqrt(nearly semidefinite)" begin
    let A = [0.9999999999999998 4.649058915617843e-16 -1.3149405273715513e-16 9.9959579317056e-17; -8.326672684688674e-16 1.0000000000000004 2.9280733590254494e-16 -2.9993900031619594e-16; 9.43689570931383e-16 -1.339206523454095e-15 1.0000000000000007 -8.550505126287743e-16; -6.245004513516506e-16 -2.0122792321330962e-16 1.183061278035052e-16 1.0000000000000002],
        B = [0.09648289218436859 0.023497875751503007 0.0 0.0; 0.023497875751503007 0.045787575150300804 0.0 0.0; 0.0 0.0 0.0 0.0; 0.0 0.0 0.0 0.0],
        C = Symmetric(A*B*A'), # semidefinite up to roundoff
        Csqrt = sqrt(C)
        @test Csqrt isa Symmetric{Float64}
        @test Csqrt*Csqrt ≈ C rtol=1e-14
    end
    let D = Symmetric(Matrix(Diagonal([1 0; 0 -1e-14])))
        @test sqrt(D) ≈ [1 0; 0 1e-7im] rtol=1e-14
        @test sqrt(D, rtol=1e-13) ≈ [1 0; 0 0] rtol=1e-14
        @test sqrt(D, rtol=1e-13)^2 ≈ D rtol=1e-13
    end
end

@testset "Multiplications symmetric/hermitian for T=$T and S=$S for size n=$n" for T in
        (Float64, (@static COMPREHENSIVE ? (Float16, Float32, BigFloat, Quaternion{Float64}) : ())...),
        S in (T <: Quaternion ? (Quaternion{Float64},) :
              (ComplexF64, (@static COMPREHENSIVE ? (ComplexF16, ComplexF32, Quaternion{Float64}) : ())...)),
        n in (3, (@static COMPREHENSIVE ? (2, 4) : ())...)
    let A = transpose(Symmetric(rand(S, n, n))), Bv = Vector(rand(T, n)), Bm = Matrix(rand(T, n,n))
        @test A * Bv ≈ Matrix(A) * Bv
        @test A * Bm ≈ Matrix(A) * Bm
        @test A * transpose(Bm) ≈ Matrix(A) * transpose(Bm)
        @test A * adjoint(Bm) ≈ Matrix(A) * adjoint(Bm)
        @test Bm * A ≈ Bm * Matrix(A)
        @test transpose(Bm) * A ≈ transpose(Bm) * Matrix(A)
        @test adjoint(Bm) * A ≈ adjoint(Bm) * Matrix(A)
        C = similar(Bm, promote_type(T, S))
        @test mul!(C, A, Bm) ≈ A * Bm
        @test mul!(adjoint(C), A, adjoint(Bm)) ≈ A * adjoint(Bm)
        @test mul!(transpose(C), A, transpose(Bm)) ≈ A * transpose(Bm)
        rand!(C)
        @test mul!(copy(C), A, Bm, 2, 3) ≈ A * Bm * 2 + C * 3
        @test mul!(copy(C), Bm, A, 2, 3) ≈ Bm * A * 2 + C * 3
        @test mul!(adjoint(copy(C)), A, adjoint(Bm), 2, 3) ≈ A * adjoint(Bm) * 2 + adjoint(C) * 3
        @test mul!(adjoint(copy(C)), adjoint(Bm), A, 2, 3) ≈ adjoint(Bm) * A * 2 + adjoint(C) * 3
        @test mul!(transpose(copy(C)), A, transpose(Bm), 2, 3) ≈ A * transpose(Bm) * 2 + transpose(C) * 3
        @test mul!(transpose(copy(C)), transpose(Bm), A, 2, 3) ≈ transpose(Bm) * A * 2 + transpose(C) * 3
        if eltype(C) <: Complex
            alpha, beta  = 4+2im, 3+im
            @test mul!(adjoint(copy(C)), A, adjoint(Bm), alpha, beta) ≈ A * adjoint(Bm) * alpha + adjoint(C) * beta
            @test mul!(adjoint(copy(C)), adjoint(Bm), A, alpha, beta) ≈ adjoint(Bm) * A * alpha + adjoint(C) * beta
            @test mul!(transpose(copy(C)), A, transpose(Bm), alpha, beta) ≈ A * transpose(Bm) * alpha + transpose(C) * beta
            @test mul!(transpose(copy(C)), transpose(Bm), A, alpha, beta) ≈ transpose(Bm) * A * alpha + transpose(C) * beta
        end
    end
    let A = adjoint(Hermitian(rand(S, n,n))), Bv = Vector(rand(T, n)), Bm = Matrix(rand(T, n,n))
        @test A * Bv ≈ Matrix(A) * Bv
        @test A * Bm ≈ Matrix(A) * Bm
        @test A * transpose(Bm) ≈ Matrix(A) * transpose(Bm)
        @test A * adjoint(Bm) ≈ Matrix(A) * adjoint(Bm)
        @test Bm * A ≈ Bm * Matrix(A)
        @test transpose(Bm) * A ≈ transpose(Bm) * Matrix(A)
        @test adjoint(Bm) * A ≈ adjoint(Bm) * Matrix(A)
        C = similar(Bm, promote_type(T, S))
        @test mul!(C, A, Bm) ≈ A * Bm
        @test mul!(adjoint(C), A, adjoint(Bm)) ≈ A * adjoint(Bm)
        @test mul!(transpose(C), A, transpose(Bm)) ≈ A * transpose(Bm)
        rand!(C)
        @test mul!(copy(C), A, Bm, 2, 3) ≈ A * Bm * 2 + C * 3
        @test mul!(copy(C), Bm, A, 2, 3) ≈ Bm * A * 2 + C * 3
        @test mul!(adjoint(copy(C)), A, adjoint(Bm), 2, 3) ≈ A * adjoint(Bm) * 2 + adjoint(C) * 3
        @test mul!(adjoint(copy(C)), adjoint(Bm), A, 2, 3) ≈ adjoint(Bm) * A * 2 + adjoint(C) * 3
        @test mul!(transpose(copy(C)), A, transpose(Bm), 2, 3) ≈ A * transpose(Bm) * 2 + transpose(C) * 3
        @test mul!(transpose(copy(C)), transpose(Bm), A, 2, 3) ≈ transpose(Bm) * A * 2 + transpose(C) * 3
        if eltype(C) <: Complex
            alpha, beta  = 4+2im, 3+im
            @test mul!(adjoint(copy(C)), A, adjoint(Bm), alpha, beta) ≈ A * adjoint(Bm) * alpha + adjoint(C) * beta
            @test mul!(adjoint(copy(C)), adjoint(Bm), A, alpha, beta) ≈ adjoint(Bm) * A * alpha + adjoint(C) * beta
            @test mul!(transpose(copy(C)), A, transpose(Bm), alpha, beta) ≈ A * transpose(Bm) * alpha + transpose(C) * beta
            @test mul!(transpose(copy(C)), transpose(Bm), A, alpha, beta) ≈ transpose(Bm) * A * alpha + transpose(C) * beta
        end
    end
    let Ahrs = transpose(Hermitian(Symmetric(rand(T, n, n)))),
        Acs = transpose(Symmetric(rand(S, n, n))),
        Ahcs = transpose(Hermitian(Symmetric(rand(S, n, n))))

        @test Ahrs * Ahrs ≈ Ahrs * Matrix(Ahrs)
        @test Ahrs * Acs ≈ Ahrs * Matrix(Acs)
        @test Acs * Acs ≈ Matrix(Acs) * Matrix(Acs)
        @test Acs * Ahrs ≈ Matrix(Acs) * Ahrs
        @test Ahrs * Ahcs ≈ Matrix(Ahrs) * Ahcs
        @test Ahcs * Ahrs ≈ Ahcs * Matrix(Ahrs)
    end
    let Ahrs = adjoint(Hermitian(Symmetric(rand(T, n, n)))),
        Acs = adjoint(Symmetric(rand(S, n, n))),
        Ahcs = adjoint(Hermitian(Symmetric(rand(S, n, n))))

        @test Ahrs * Ahrs ≈ Ahrs * Matrix(Ahrs)
        @test Ahcs * Ahcs ≈ Matrix(Ahcs) * Matrix(Ahcs)
        @test Ahrs * Ahcs ≈ Ahrs * Matrix(Ahcs)
        @test Acs * Ahcs ≈ Acs * Matrix(Ahcs)
        @test Ahcs * Ahrs ≈ Matrix(Ahcs) * Ahrs
        @test Ahcs * Acs ≈ Matrix(Ahcs) * Acs
    end
end

@testset "Addition/subtraction with SymTridiagonal" begin
    TR = SymTridiagonal(randn(Float64,5), randn(Float64,4))
    TC = SymTridiagonal(randn(ComplexF64,5), randn(ComplexF64,4))
    SR = Symmetric(randn(Float64,5,5))
    SC = Symmetric(randn(ComplexF64,5,5))
    HR = Hermitian(randn(Float64,5,5))
    HC = Hermitian(randn(ComplexF64,5,5))
    for op = (+,-)
        for T = (TR, TC), S = (SR, SC)
            @test op(T, S) == op(Array(T), S)
            @test op(S, T) == op(S, Array(T))
            @test op(T, S) isa Symmetric
            @test op(S, T) isa Symmetric
        end
        for H = (HR, HC)
            for T = (TR, TC)
                @test op(T, H) == op(Array(T), H)
                @test op(H, T) == op(H, Array(T))
            end
            @test op(TR, H) isa Hermitian
            @test op(H, TR) isa Hermitian
        end
    end
end

@testset "hermitian part" begin
    # one real floating-point type and one complex non-floating-point type cover both
    # branches below; the other types run in comprehensive mode
    for T in (Float32, Complex{Int32},
              (@static COMPREHENSIVE ? (Complex{Float32}, Int32, Rational{Int32}, Complex{Rational{Int32}}) : ())...)
        f, f!, t = hermitianpart, hermitianpart!, T <: Real ? transpose : adjoint
        X = T[1 2 3; 4 5 6; 7 8 9]
        T <: Complex && (X .+= im .* X)
        Xc = copy(X)
        Y = (X + t(X)) / 2
        U = f(X)
        L = f(X, :L)
        @test U isa Hermitian
        @test L isa Hermitian
        @test U.uplo == 'U'
        @test L.uplo == 'L'
        @test U == L == Y
        if T <: AbstractFloat || real(T) <: AbstractFloat
            HU = f!(X)
            @test HU == Y
            @test triu(X) == triu(Y)
            HL = f!(Xc, :L)
            @test HL == Y
            @test tril(Xc) == tril(Y)
        end
    end
    @test_throws DimensionMismatch hermitianpart(ones(1,2))
    for T in (Float64, ComplexF64), uplo in (:U, :L)
        A = [randn(T, 2, 2) for _ in 1:2, _ in 1:2]
        Aherm = hermitianpart(A, uplo)
        @test Aherm == Aherm.data == (A + A')/2
        @test Aherm isa Hermitian
        @test Aherm.uplo == LinearAlgebra.char_uplo(uplo)
    end
    @testset "hermitianpart for numbers" begin
        @test hermitianpart(3 + 4im) == 3
        @test hermitianpart(5) == 5.0
        @test hermitianpart(2.5 + 4.3im) == 2.5
        @test hermitianpart(-1 + 0im) == -1
    end
end

@testset "Structured display" begin
    @testset "Diagonal" begin
        d = 10:13
        D = Diagonal(d)
        for uplo in (:L, :U), SymHerm in (Symmetric, Hermitian)
            S = SymHerm(D, uplo)
            @test sprint(Base.print_matrix, S) == sprint(Base.print_matrix, D)
        end

        d = (10:13) .+ 2im
        D = Diagonal(d)
        DR = Diagonal(complex.(real.(d)))
        for uplo in (:L, :U)
            H = Hermitian(D, uplo)
            @test sprint(Base.print_matrix, H) == sprint(Base.print_matrix, DR)

            S = Symmetric(D, uplo)
            @test sprint(Base.print_matrix, S) == sprint(Base.print_matrix, D)
        end
    end
    @testset "Bidiagonal" begin
        dv, ev = 1:4, 1:3
        ST = SymTridiagonal(dv, ev)
        D = Diagonal(dv)
        for B_uplo in (:L, :U)
            B = Bidiagonal(dv, ev, B_uplo)
            for Sym_uplo in (:L, :U), SymHerm in (Symmetric, Hermitian)
                SB = SymHerm(B, Sym_uplo)
                teststr = sprint(Base.print_matrix, Sym_uplo == B_uplo ? ST : D)
                @test sprint(Base.print_matrix, SB) == teststr
                SB = SymHerm(Transpose(B), Sym_uplo)
                teststr = sprint(Base.print_matrix, Sym_uplo == B_uplo ? D : ST)
                @test sprint(Base.print_matrix, SB) == teststr
            end
        end
    end
    @testset "Tridiagonal" begin
        superd, d, subd = 3:5, 10:13, 1:3
        for uplo in (:U, :L), SymHerm in (Symmetric, Hermitian)
            S = SymHerm(Tridiagonal(subd, d, superd), uplo)
            ST = SymTridiagonal(d, uplo == :U ? superd : subd)
            @test sprint(Base.print_matrix, S) == sprint(Base.print_matrix, ST)
        end

        superd, d, subd = collect((3:5)*im), collect(Complex{Int}, 10:13), collect((1:3)*im)
        for uplo in (:U, :L)
            S = Symmetric(Tridiagonal(subd, d, superd), uplo)
            ST = SymTridiagonal(d, uplo == :U ? superd : subd)
            @test sprint(Base.print_matrix, S) == sprint(Base.print_matrix, ST)

            H = Hermitian(Tridiagonal(subd, d, superd), uplo)
            T = Tridiagonal(uplo == :L ? subd : conj(superd), d, uplo == :U ? superd : conj(subd))
            @test sprint(Base.print_matrix, H) == sprint(Base.print_matrix, T)
        end
    end
end

@testset "symmetric/hermitian for matrices" begin
    A = [1 2; 3 4]
    @test LinearAlgebra.symmetric(A) === Symmetric(A)
    @test LinearAlgebra.symmetric(A, :L) === Symmetric(A, :L)
    @test LinearAlgebra.hermitian(A) === Hermitian(A)
    @test LinearAlgebra.hermitian(A, :L) === Hermitian(A, :L)
end

@testset "custom axes" begin
    SZA = SizedArrays.SizedArray{(2,2)}([1 2; 3 4])
    for T in (Symmetric, Hermitian)
        S = T(SZA)
        r = SizedArrays.SOneTo(2)
        @test axes(S) === (r,r)
    end
end

@testset "Matrix elements" begin
    M = [UpperTriangular([1 2; 3 4]) for i in 1:2, j in 1:2]
    for T in (Symmetric, Hermitian)
        H = T(M)
        A = Array(H)
        @test A isa Matrix
        @test A == H
        A = Array{Matrix{Int}}(H)
        @test A isa Matrix{Matrix{Int}}
        @test A == H
    end
end

@testset "conj for immutable" begin
    S = Symmetric(reshape((1:16)*im, 4, 4))
    @test conj(S) == conj(Array(S))
    H = Hermitian(reshape((1:16)*im, 4, 4))
    @test conj(H) == conj(Array(H))
end

@testset "copyto! with aliasing (#39460)" begin
    M = Matrix(reshape(1:36, 6, 6))
    @testset for T in (Symmetric, Hermitian), uploA in (:U, :L), uploB in (:U, :L)
        A = T(view(M, 1:5, 1:5), uploA)
        A2 = copy(A)
        B = T(view(M, 2:6, 2:6), uploB)
        @test copyto!(B, A) == A2

        A = view(M, 2:4, 2:4)
        B = T(view(M, 1:3, 1:3), uploB)
        B2 = copy(B)
        @test copyto!(A, B) == B2
    end
end

@testset "copyto with incompatible sizes" begin
    A = zeros(3,3); B = zeros(2,2)
    @testset "copyto with incompatible sizes" begin
        for T in (Symmetric, Hermitian)
            @test_throws BoundsError copyto!(T(B), T(A))
            @test_throws "Cannot set a non-diagonal index" copyto!(T(A), T(B))
        end
    end
end

@testset "getindex with Integers" begin
    M = reshape(1:4,2,2)
    for ST in (Symmetric, Hermitian)
        S = ST(M)
        @test_throws "invalid index" S[true, true]
        @test S[1,2] == S[Int8(1),UInt16(2)] == S[big(1), Int16(2)]
    end
end

@testset "tr for block matrices" begin
    m = [1 2; 3 4]
    for b in (m, m * (1 + im))
        M = fill(b, 3, 3)
        for ST in (Symmetric, Hermitian)
            S = ST(M)
            @test tr(S) == sum(diag(S))
        end
    end
end

@testset "setindex! returns the destination" begin
    M = rand(2,2)
    for T in (Symmetric, Hermitian)
        S = T(M)
        @test setindex!(S, 0, 2, 2) === S
    end
end

@testset "partly initialized matrices" begin
    a = Matrix{BigFloat}(undef, 2,2)
    a[1] = 1; a[3] = 1; a[4] = 1
    h = Hermitian(a)
    s = Symmetric(a)
    d = Diagonal([1,1])
    symT = SymTridiagonal([1 1;1 1])
    @test h+d == Array(h) + Array(d)
    @test h+symT == Array(h) + Array(symT)
    @test s+d == Array(s) + Array(d)
    @test s+symT == Array(s) + Array(symT)
    @test h-d == Array(h) - Array(d)
    @test h-symT == Array(h) - Array(symT)
    @test s-d == Array(s) - Array(d)
    @test s-symT == Array(s) - Array(symT)
    @test d+h == Array(d) + Array(h)
    @test symT+h == Array(symT) + Array(h)
    @test d+s == Array(d) + Array(s)
    @test symT+s == Array(symT) + Array(s)
    @test d-h == Array(d) - Array(h)
    @test symT-h == Array(symT) - Array(h)
    @test d-s == Array(d) - Array(s)
    @test symT-s == Array(symT) - Array(s)
end

@testset "issue #56283" begin
    a = 1.0
    D = Diagonal(randn(10))
    H = Hermitian(D*D')
    @test a*H == H
end

@testset "trigonometric functions for Integer matrices" begin
    A = diagm(0=>1:4, 1=>1:3, -1=>1:3)
    for B in (Symmetric(A), Symmetric(complex.(A)))
        SC = @inferred(sincos(B))
        @test SC[1] ≈ sin(B)
        @test SC[2] ≈ cos(B)
        @test cos(A) ≈ real(exp(im*A))
        @test sin(A) ≈ imag(exp(im*A))
    end
end

@testset "copyto! with mismatched uplo" begin
    for (S,tf) in ((Symmetric, transpose), (Hermitian, adjoint))
        for (uplo1,uplo2) in [(:U,:L), (:L, :U)]
            M = Matrix{Complex{BigFloat}}(undef, 2, 2)
            M[1,1] = M[2,2] = 3
            isupper = uplo1 == :U
            M[1+!isupper, 1+isupper] = 4+3im
            H1 = S(M, uplo1)
            H2 = 2 * S(tf(M), uplo2)
            copyto!(H2, H1)
            @test H2 == H1
        end
    end
end

@testset "block-symmetric setindex!" begin
    A = fill([1 2; 3 4], 2, 2)
    v = [1 2; 3 4]
    H = Hermitian(A)
    h_msg = "cannot set a diagonal element of a hermitian matrix to a non-hermitian value"
    @test_throws h_msg H[1,1] = v
    S = Symmetric(A)
    s_msg = "cannot set a diagonal element of a symmetric matrix to an asymmetric value"
    @test_throws s_msg S[1,1] = v
end

@testset "fillstored!" begin
    A = zeros(4,4)
    for T in (Symmetric, Hermitian)
        A .= 0
        LinearAlgebra.fillstored!(T(A), 2)
        @test all(==(2), T(A))
    end
end

@testset "asin/acos/acosh/tanh for matrix outside the real domain" begin
    M = [0 2;2 0] #eigenvalues are ±2
    for T ∈ (Float64, ComplexF64, (@static COMPREHENSIVE ? (Float32, ComplexF32) : ())...)
        M2 = Hermitian(T.(M))
        @test sin(asin(M2)) ≈ M2
        @test cos(acos(M2)) ≈ M2
        @test cosh(acosh(M2)) ≈ M2
        @test tanh(atanh(M2)) ≈ M2
    end
end

@testset "type inference of matrix functions" begin
    for T ∈ (Float64, ComplexF64, (@static COMPREHENSIVE ? (Float32, ComplexF32) : ())...)
        a = randn(T, 2, 2)
        syma = Symmetric(a)
        symtria = SymTridiagonal(syma)
        herma = Hermitian(a)
        #nasty functions
        for f in (x->x^real(T)(0.3), sqrt, log, asin, acos, acosh, atanh)
            if T <: Real
                @test @inferred(Matrix{Complex{T}}, f(a)) isa Matrix
                @test @inferred(Symmetric{Complex{T}}, f(syma)) isa Symmetric
                @test @inferred(Symmetric{Complex{T}}, f(symtria)) isa Symmetric
                @test @inferred(Symmetric{Complex{T}}, f(herma)) isa Union{Symmetric{Complex{T}}, Hermitian{T}}
            else
                @test @inferred(f(a)) isa Matrix{T}
                @test @inferred(Matrix{T}, f(herma)) isa Union{Matrix{T}, Hermitian{T}}
            end
        end
        #nice functions
        for f in (x->x^2, exp, cos, sin, tan, cosh, sinh, tanh, atan, asinh, cbrt, abs)
            if T <: Real
                f != abs && @test @inferred(f(a)) isa Matrix{T}
                @test @inferred(f(syma)) isa Symmetric{T}
                @test @inferred(f(symtria)) isa Symmetric{T}
                @test @inferred(f(herma)) isa Hermitian{T}
            else
                f != cbrt && f != abs && @test @inferred(f(a)) isa Matrix{T}
                @test @inferred(f(herma)) isa Hermitian{T}
            end
            f == abs && @test @inferred(f(a)) isa Hermitian{T}
        end
        #special case cis
        if T <: Real
            @test @inferred(cis(a)) isa Matrix{Complex{T}}
            @test @inferred(cis(syma)) isa Symmetric{Complex{T}}
            @test @inferred(cis(symtria)) isa Symmetric{Complex{T}}
            @test @inferred(cis(herma)) isa Symmetric{Complex{T}}
        else
            @test @inferred(cis(a)) isa Matrix{T}
            @test @inferred(cis(herma)) isa Matrix{T}
        end
        #special case sincos
        if T <: Real
            @test @inferred(sincos(syma)) isa Tuple{Symmetric{T}, Symmetric{T}}
            @test @inferred(sincos(symtria)) isa Tuple{Symmetric{T}, Symmetric{T}}
        end
        @test @inferred(sincos(a)) isa Tuple{Matrix{T}, Matrix{T}}
        @test @inferred(sincos(herma)) isa Tuple{Hermitian{T}, Hermitian{T}}
    end
end

@testset "fillband!" begin
    A = zeros(4,4)
    @testset for T in (Symmetric, Hermitian), uplo in (:U, :L)
        A .= 0
        S = T(A, uplo)
        LinearAlgebra.fillband!(S, 2, -2, 2)
        @test all(all(==(2), diagview(S, k)) for k in -2:2)
        @test iszero(diagview(S, -3))
        @test iszero(diagview(S, 3))
        LinearAlgebra.fillband!(S, 4, -1, 1)
        @test all(all(==(4), diagview(S, k)) for k in -1:1)
        @test all(==(2), diagview(S, -2))
        @test all(==(2), diagview(S, 2))
    end
    msg = "cannot fill Hermitian matrix with a non-hermitian value"
    @test_throws msg LinearAlgebra.fillband!(Hermitian(A), 2im, -3, 3)
    msg = "lower and upper bands must be equal in magnitude and opposite in sign, got l=0, u=1"
    @test_throws msg LinearAlgebra.fillband!(Symmetric(A), 2, 0, 1)
end

@testset "sym_uplo" begin
    @test LinearAlgebra.sym_uplo('U') == :U
    @test LinearAlgebra.sym_uplo('L') == :L
    @test_throws ArgumentError LinearAlgebra.sym_uplo('N')
end

@testset "uplo" begin
    S = Symmetric([1 2; 3 4], :U)
    @test LinearAlgebra.uplo(S) == :U
    H = Hermitian([1 2; 3 4], :L)
    @test LinearAlgebra.uplo(H) == :L
end

# For testing zero forwarding to parent array type
struct ZeroTestWrap{T} <: AbstractArray{T,2}
    parent::Matrix{T}
end
Base.size(A::ZeroTestWrap) = size(A.parent)
Base.getindex(A::ZeroTestWrap, i, j) = A.parent[i,j]
Base.zero(A::ZeroTestWrap) = ZeroTestWrap(zero(A.parent))

@testset "zero forwarding" begin
    for T in (Symmetric, Hermitian)
        Z = zero(T(ZeroTestWrap([1 2; 2 3])))
        @test Z isa T
        @test parent(Z) isa ZeroTestWrap
        @test iszero(Z)
    end
    # strided case uses fill!
    @test iszero(zero(Symmetric(rand(4, 4))))
    @test zero(Symmetric(rand(4, 4))) isa Symmetric
    @test iszero(zero(Hermitian(rand(ComplexF64, 4, 4))))
    @test zero(Hermitian(rand(ComplexF64, 4, 4))) isa Hermitian
end

@testset "logabsdet of a Hermitian matrix has a real sign" begin
    for T in (Float64, ComplexF64, Complex{BigFloat}), uplo in (:U, :L)
        # indefinite, with a 2-by-2 pivot in the Bunch-Kaufman factorization
        A = T <: Complex ? T[0 1+2im 3; 1-2im 0 1im; 3 -1im 0] : T[0 1 3; 1 0 1; 3 1 0]
        for H in (Hermitian(A, uplo), Hermitian(T[2 0; 0 -3], uplo))
            l, s = @inferred logabsdet(H)
            @test s isa real(T)
            @test s ≈ sign(det(H))
            @test exp(l) * s ≈ det(H)
            @test l ≈ logabsdet(Matrix(H))[1]
        end
    end
end

# an element type that is neither a number nor a matrix, with its own symmetric_type
struct SymEltype end
Base.transpose(x::SymEltype) = x
Base.adjoint(x::SymEltype) = x
LinearAlgebra.symmetric_type(::Type{SymEltype}) = SymEltype
LinearAlgebra.hermitian_type(::Type{SymEltype}) = SymEltype

@testset "symmetric_type/hermitian_type for a custom eltype" begin
    @test LinearAlgebra.symmetric_type(Matrix{SymEltype}) == Symmetric{SymEltype, Matrix{SymEltype}}
    @test LinearAlgebra.hermitian_type(Matrix{SymEltype}) == Hermitian{SymEltype, Matrix{SymEltype}}
    M = fill(SymEltype(), 2, 2)
    @test LinearAlgebra.symmetric(M, :U) isa Symmetric{SymEltype, Matrix{SymEltype}}
    @test LinearAlgebra.hermitian(M, :U) isa Hermitian{SymEltype, Matrix{SymEltype}}
end

@testset "Symmetric/Hermitian corner cases" begin
    A = [1.0 2; 3 4]
    for W in (Symmetric, Hermitian)
        # destination of a different shape: elements are copied in linear order
        @test copyto!(zeros(1, 4), W(A)) == reshape(vec(Matrix(W(A))), 1, 4)
        S = W([1.0 2; 2 3], :U)
        @test_throws ArgumentError kron!(W(zeros(4, 4), :L), S, S)
        @test_throws ArgumentError kron!(W(zeros(4, 4), :U), W(A, :L), W(A, :L))
    end
    # a nonreal entry in the stored lower triangle
    C = ComplexF64[1 0; im 1]
    @test !isreal(Symmetric(C, :L))
    @test !isreal(Hermitian(C, :L))
    @test isreal(Symmetric(C, :U)) && isreal(Hermitian(C, :U))
end

@testset "det and logdet with NaN" begin
    # Bunch-Kaufman reports a NaN pivot like a zero pivot, which must not give a zero determinant
    for A in (Symmetric([1.0 2; 2 NaN]), Hermitian(ComplexF64[1 2im; -2im NaN]), Symmetric(ComplexF64[1 2; 2 NaN]))
        @test isnan(det(A))
        @test isnan(logdet(A))
        @test isnan(first(logabsdet(A)))
    end
    # the generic implementation
    @test isnan(det(bunchkaufman(Symmetric(big.([1.0 2; 2 NaN])); check=false)))
    # singular matrices still have a zero determinant
    for A in (Symmetric([1.0 2 3; 2 4 6; 3 6 10]), Hermitian(ComplexF64[1 1im; -1im 1]))
        @test det(A) == 0
        @test logdet(A) == -Inf
        @test logabsdet(A) == (-Inf, 0)
    end
end

@testset "factorization of integer matrices #1871" begin
    S = Symmetric([1 2; 2 3])
    b = [1, 2]
    @test isa(S \ b, Vector{Float64})
    @test isa(det(S), Float64)
    @test isa(logabsdet(S), Tuple{Float64,Float64})
end

@testset "factorize for generic element types, uplo = $uplo" for uplo in (:U, :L)
    # The parents are not symmetric or Hermitian: the triangle that `uplo` does not refer to
    # holds unrelated values, and the Hermitian ones have non-real diagonals. So the tests check
    # that only the referenced triangle is used, and for Hermitian matrices only the real part
    # of the diagonal.
    withjunk(M, G) = uplo == :U ? triu(M) + tril(G, -1) : tril(M) + triu(G, 1)
    G = [10 11 12; 13 14 15; 16 17 18]
    # rational matrices are factorized exactly with Bunch-Kaufman, here with 2-by-2 pivots
    S = Symmetric(Rational{BigInt}.(withjunk([0 1 2; 1 0 3; 2 3 0], G)), uplo)
    b = Rational{BigInt}[1, 2, 3]
    F = factorize(S)
    @test F isa LinearAlgebra.BunchKaufman{Rational{BigInt}}
    @test any(<(0), F.ipiv)
    @test S \ b isa Vector{Rational{BigInt}}
    @test S \ b == Matrix(S) \ b
    @test S \ [b b] isa Matrix{Rational{BigInt}}
    @test S \ [b b] == Matrix(S) \ [b b]
    @test det(S) isa Rational{BigInt}
    @test det(S) == 12
    H = Hermitian(Complex{Rational{Int}}.(withjunk([2+7im im; -im 3-im], G[1:2, 1:2])), uplo)
    bc = Complex{Rational{Int}}[1, 1]
    @test H \ bc isa Vector{Complex{Rational{Int}}}
    @test H \ bc == Matrix(H) \ bc
    @test det(H) isa Rational{Int}
    @test det(H) == 5
    # non-BLAS floating-point types also use Bunch-Kaufman, and the determinant is the product
    # of the pivots, which is exact here, unlike `exp(logabsdet(A))`
    M = withjunk([4 1 2; 1 -3 0; 2 0 5], G)
    A = Symmetric(big.(M), uplo)
    @test factorize(A) isa LinearAlgebra.BunchKaufman{BigFloat}
    @test det(A) == -53
    # Hermitian quaternion matrices also use Bunch-Kaufman
    Q = Hermitian(randn(Quaternion{Float64}, 3, 3), uplo)
    FQ = factorize(Q)
    @test FQ isa LinearAlgebra.BunchKaufman{Quaternion{Float64}}
    @test Matrix(FQ) ≈ Q
    # types that the generic Bunch-Kaufman factorization does not support fall back to LU
    D = Symmetric(Dual.(float.(M), float.(M)), uplo)
    @test factorize(D) isa LU
    @test det(D) == Dual(-53.0, -159.0)
end

end # module TestSymmetric
