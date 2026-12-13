# This file is a part of Julia. License is MIT: https://julialang.org/license

module TestTriangular

isdefined(Main, :pruned_old_LA) || @eval Main include("prune_old_LA.jl")

using Test, LinearAlgebra, Random
using LinearAlgebra: errorbounds, transpose!, BandIndex
using Test: GenericArray

const TESTDIR = joinpath(dirname(pathof(LinearAlgebra)), "..", "test")
const TESTHELPERS = joinpath(TESTDIR, "testhelpers", "testhelpers.jl")
isdefined(Main, :LinearAlgebraTestHelpers) || Base.include(Main, TESTHELPERS)

using Main.LinearAlgebraTestHelpers.SizedArrays
using Main.LinearAlgebraTestHelpers.FillArrays
using Main.LinearAlgebraTestHelpers.ImmutableArrays
using Main.LinearAlgebraTestHelpers.Quaternions
using Main.LinearAlgebraTestHelpers: COMPREHENSIVE

n = 9
Random.seed!(123)

struct MyTriangular{T, A<:LinearAlgebra.AbstractTriangular{T}} <: LinearAlgebra.AbstractTriangular{T}
    data :: A
end
Base.size(A::MyTriangular) = size(A.data)
Base.getindex(A::MyTriangular, i::Int, j::Int) = A.data[i,j]

@testset "Test basic type functionality" begin
    @test_throws DimensionMismatch LowerTriangular(randn(5, 4))
    @test LowerTriangular(randn(3, 3)) |> t -> [size(t, i) for i = 1:3] == [size(Matrix(t), i) for i = 1:3]
end

@testset "non-strided arithmetic" begin
    for (T,T1) in ((UpperTriangular, UnitUpperTriangular), (LowerTriangular, UnitLowerTriangular))
        U = T(reshape(1:16, 4, 4))
        M = Matrix(U)
        @test -U == -M
        U1 = T1(reshape(1:16, 4, 4))
        M1 = Matrix(U1)
        @test -U1 == -M1
        for op in (+, -)
            for (A, MA) in ((U, M), (U1, M1)), (B, MB) in ((U, M), (U1, M1))
                @test op(A, B) == op(MA, MB)
            end
        end
        @test imag(U) == zero(U)
    end
end

@testset "Matrix square root" begin
    Atn = UpperTriangular([-1 1 2; 0 -2 2; 0 0 -3])
    Atp = UpperTriangular([1 1 2; 0 2 2; 0 0 3])
    Atu = UnitUpperTriangular([1 1 2; 0 1 2; 0 0 1])
    @test sqrt(Atn) |> t->t*t ≈ Atn
    @test sqrt(Atn) isa UpperTriangular
    @test typeof(sqrt(Atn)[1,1]) <: Complex
    @test sqrt(Atp) |> t->t*t ≈ Atp
    @test sqrt(Atp) isa UpperTriangular
    @test typeof(sqrt(Atp)[1,1]) <: Real
    @test typeof(sqrt(complex(Atp))[1,1]) <: Complex
    @test sqrt(Atu) |> t->t*t ≈ Atu
    @test sqrt(Atu) isa UnitUpperTriangular
    @test typeof(sqrt(Atu)[1,1]) <: Real
    @test typeof(sqrt(complex(Atu))[1,1]) <: Complex
end

@testset "matrix square root quasi-triangular blockwise" begin
    @testset for T in (Float32, Float64, ComplexF32, ComplexF64)
        schurA = schur(rand(T, 100, 100)^2)
        A = schurA.T
        @test LinearAlgebra.sqrt_quasitriu(A, schurA.values; blockwidth=16)^2 ≈ A
    end
    n = 256
    A = rand(ComplexF64, n, n)
    schurA = schur(A)
    U = schurA.T
    Ubig = Complex{BigFloat}.(U)
    @test LinearAlgebra.sqrt_quasitriu(U, schurA.values; blockwidth=64) ≈ LinearAlgebra.sqrt_quasitriu(Ubig, schurA.values; blockwidth=64)
end

@testset "sylvester quasi-triangular blockwise" begin
    @testset for T in (Float32, Float64, ComplexF32, ComplexF64), m in (15, 40), n in (15, 45)
        A = schur(rand(T, m, m)).T
        B = schur(rand(T, n, n)).T
        C = randn(T, m, n)
        Ccopy = copy(C)
        X = LinearAlgebra._sylvester_quasitriu!(A, B, C; blockwidth=16)
        @test X === C
        @test A * X + X * B ≈ -Ccopy

        @testset "test raise=false does not break recursion" begin
            Az = zero(A)
            Bz = zero(B)
            C2 = copy(Ccopy)
            @test_throws LAPACKException LinearAlgebra._sylvester_quasitriu!(Az, Bz, C2; blockwidth=16)
            m == n || @test any(C2 .== Ccopy)  # recursion broken
            C3 = copy(Ccopy)
            X3 = LinearAlgebra._sylvester_quasitriu!(Az, Bz, C3; blockwidth=16, raise=false)
            @test !any(X3 .== Ccopy)  # recursion not broken
        end
    end
end

@testset "check matrix logarithm type-inferable" for elty in (Float32,Float64,ComplexF32,ComplexF64)
    A = UpperTriangular(exp(triu(randn(elty, n, n))))
    @inferred Union{typeof(A),typeof(complex(A))} log(A)
    @test exp(Matrix(log(A))) ≈ A
    if elty <: Real
        @test typeof(log(A)) <: UpperTriangular{elty}
        @test typeof(log(complex(A))) <: UpperTriangular{complex(elty)}
        @test isreal(log(complex(A)))
        @test log(complex(A)) ≈ log(A)
    end

    Au = UnitUpperTriangular(exp(triu(randn(elty, n, n), 1)))
    @inferred Union{typeof(A),typeof(complex(A))} log(Au)
    @test exp(Matrix(log(Au))) ≈ Au
    if elty <: Real
        @test typeof(log(Au)) <: UpperTriangular{elty}
        @test typeof(log(complex(Au))) <: UpperTriangular{complex(elty)}
        @test isreal(log(complex(Au)))
        @test log(complex(Au)) ≈ log(Au)
    end
end

@testset "matrix log for non-BlasFloat matrices" begin
    for T in (Int,)
        A = UpperTriangular(T[1 2; 0 4])
        B = log(float(A))
        @test log(A) ≈ log(complex(A)) ≈ B
    end
end

Areal   = randn(n, n)/2
Aimg    = randn(n, n)/2
A2real  = randn(n, n)/2
A2img   = randn(n, n)/2

@testset for eltya in (Float32, Float64, ComplexF32, ComplexF64, BigFloat, Int)
    A = eltya == Int ? rand(1:7, n, n) : convert(Matrix{eltya}, eltya <: Complex ? complex.(Areal, Aimg) : Areal)
    εa = eps(abs(float(one(eltya))))

    for eltyb in (Float32, Float64, ComplexF32, ComplexF64)
        εb = eps(abs(float(one(eltyb))))
        ε = max(εa,εb)

        @testset "Solve upper triangular system" begin
            Atri = UpperTriangular(lu(A).U) |> t -> eltya <: Complex && eltyb <: Real ? real(t) : t # Here the triangular matrix can't be too badly conditioned
            b = convert(Matrix{eltyb}, Matrix(Atri)*fill(1., n, 2))
            x = Atri \ b

            # Test error estimates
            if eltya != BigFloat && eltyb != BigFloat
                for i = 1:2
                    @test norm(x[:,1] .- 1) <= errorbounds(UpperTriangular(A), x, b)[1][i]
                end
            end

            # Test forward error [JIN 5705] if this is not a BigFloat
            γ = n*ε/(1 - n*ε)
            if eltya != BigFloat
                bigA = big.(Atri)
                x̂ = fill(1., n, 2)
                for i = 1:size(b, 2)
                    @test norm(x̂[:,i] - x[:,i], Inf)/norm(x̂[:,i], Inf) <= condskeel(bigA, x̂[:,i])*γ/(1 - condskeel(bigA)*γ)
                end
            end

            # Test backward error [JIN 5705]
            for i = 1:size(b, 2)
                @test norm(abs.(b[:,i] - Atri*x[:,i]), Inf) <= γ * norm(Atri, Inf) * norm(x[:,i], Inf)
            end
        end

        @testset "Solve lower triangular system" begin
            Atri = LowerTriangular(lu(A).L) |> t -> eltya <: Complex && eltyb <: Real ? real(t) : t # Here the triangular matrix can't be too badly conditioned
            b = convert(Matrix{eltyb}, Matrix(Atri)*fill(1., n, 2))
            x = Atri \ b

            # Test error estimates
            if eltya != BigFloat && eltyb != BigFloat
                for i = 1:2
                    @test norm(x[:,1] .- 1) <= errorbounds(LowerTriangular(A), x, b)[1][i]
                end
            end

            # Test forward error [JIN 5705] if this is not a BigFloat
            γ = n*ε/(1 - n*ε)
            if eltya != BigFloat
                bigA = big.(Atri)
                x̂ = fill(1., n, 2)
                for i = 1:size(b, 2)
                    @test norm(x̂[:,i] - x[:,i], Inf)/norm(x̂[:,i], Inf) <= condskeel(bigA, x̂[:,i])*γ/(1 - condskeel(bigA)*γ)
                end
            end

            # Test backward error [JIN 5705]
            for i = 1:size(b, 2)
                @test norm(abs.(b[:,i] - Atri*x[:,i]), Inf) <= γ * norm(Atri, Inf) * norm(x[:,i], Inf)
            end
        end
    end
end

@testset "triangularity/diagonality of triangular views (#10742)" begin
    @test istril(UpperTriangular(diagm(0 => [1,2,3,4])))
    @test istriu(LowerTriangular(diagm(0 => [1,2,3,4])))
    @test isdiag(UpperTriangular(diagm(0 => [1,2,3,4])))
    @test isdiag(LowerTriangular(diagm(0 => [1,2,3,4])))
    @test !isdiag(UpperTriangular(rand(4, 4)))
    @test !isdiag(LowerTriangular(rand(4, 4)))
end

# Test throwing in fallbacks for non BlasFloat/BlasComplex in A_rdiv_Bx!
let n = 5
    A = rand(Float16, n, n)
    B = rand(Float16, n-1, n-1)
    @test_throws DimensionMismatch rdiv!(A, LowerTriangular(B))
    @test_throws DimensionMismatch rdiv!(A, UpperTriangular(B))
    @test_throws DimensionMismatch rdiv!(A, UnitLowerTriangular(B))
    @test_throws DimensionMismatch rdiv!(A, UnitUpperTriangular(B))

    @test_throws DimensionMismatch rdiv!(A, adjoint(LowerTriangular(B)))
    @test_throws DimensionMismatch rdiv!(A, adjoint(UpperTriangular(B)))
    @test_throws DimensionMismatch rdiv!(A, adjoint(UnitLowerTriangular(B)))
    @test_throws DimensionMismatch rdiv!(A, adjoint(UnitUpperTriangular(B)))

    @test_throws DimensionMismatch rdiv!(A, transpose(LowerTriangular(B)))
    @test_throws DimensionMismatch rdiv!(A, transpose(UpperTriangular(B)))
    @test_throws DimensionMismatch rdiv!(A, transpose(UnitLowerTriangular(B)))
    @test_throws DimensionMismatch rdiv!(A, transpose(UnitUpperTriangular(B)))
end

@test isdiag(LowerTriangular(UpperTriangular(randn(3,3))))
@test isdiag(UpperTriangular(LowerTriangular(randn(3,3))))

# Issue 16196
@test UpperTriangular(Matrix(1.0I, 3, 3)) \ view(fill(1., 3), [1,2,3]) == fill(1., 3)

@testset "reverse" begin
    A = randn(5, 5)
    for (T, Trev) in ((UpperTriangular, LowerTriangular),
            (UnitUpperTriangular, UnitLowerTriangular),
            (LowerTriangular, UpperTriangular),
            (UnitLowerTriangular, UnitUpperTriangular))
        A = T(randn(5, 5))
        AM = Matrix(A)
        @test reverse(A, dims=1) == reverse(AM, dims=1)
        @test reverse(A, dims=2) == reverse(AM, dims=2)
        @test reverse(A)::Trev == reverse(AM)
    end
end

# dimensional correctness:
const TESTDIR = joinpath(Sys.BINDIR, "..", "share", "julia", "test")

@testset "AbstractArray constructor should preserve underlying storage type" begin
    # tests corresponding to #34995
    local m = 4
    local T, S = Float32, Float64
    immutablemat = ImmutableArray(randn(T,m,m))
    for TriType in (UpperTriangular, LowerTriangular, UnitUpperTriangular, UnitLowerTriangular)
        trimat = TriType(immutablemat)
        @test convert(AbstractArray{S}, trimat).data isa ImmutableArray{S}
        @test convert(AbstractMatrix{S}, trimat).data isa ImmutableArray{S}
        @test AbstractArray{S}(trimat).data isa ImmutableArray{S}
        @test AbstractMatrix{S}(trimat).data isa ImmutableArray{S}
        @test convert(AbstractArray{S}, trimat) == trimat
        @test convert(AbstractMatrix{S}, trimat) == trimat
    end
end

@testset "inplace mul of appropriate types should preserve triangular structure" begin
    for elty1 in (Float64, ComplexF32), elty2 in (Float64, ComplexF32)
        T = promote_type(elty1, elty2)
        M1 = rand(elty1, 5, 5)
        M2 = rand(elty2, 5, 5)
        A = UpperTriangular(M1)
        A2 = UpperTriangular(M2)
        Au = UnitUpperTriangular(M1)
        Au2 = UnitUpperTriangular(M2)
        B = LowerTriangular(M1)
        B2 = LowerTriangular(M2)
        Bu = UnitLowerTriangular(M1)
        Bu2 = UnitLowerTriangular(M2)

        @test mul!(similar(A), A, A)::typeof(A) == A*A
        @test mul!(similar(A, T), A, A2) ≈ A*A2
        @test mul!(similar(A, T), A2, A) ≈ A2*A
        @test mul!(typeof(similar(A, T))(A), A, A2, 2.0, 3.0) ≈ 2.0*A*A2 + 3.0*A
        @test mul!(typeof(similar(A2, T))(A2), A2, A, 2.0, 3.0) ≈ 2.0*A2*A + 3.0*A2

        @test mul!(similar(A), A, Au)::typeof(A) == A*Au
        @test mul!(similar(A), Au, A)::typeof(A) == Au*A
        @test mul!(similar(Au), Au, Au)::typeof(Au) == Au*Au
        @test mul!(similar(A, T), A, Au2) ≈ A*Au2
        @test mul!(similar(A, T), Au2, A) ≈ Au2*A
        @test mul!(similar(Au2), Au2, Au2) == Au2*Au2

        @test mul!(similar(B), B, B)::typeof(B) == B*B
        @test mul!(similar(B, T), B, B2) ≈ B*B2
        @test mul!(similar(B, T), B2, B) ≈ B2*B
        @test mul!(typeof(similar(B, T))(B), B, B2, 2.0, 3.0) ≈ 2.0*B*B2 + 3.0*B
        @test mul!(typeof(similar(B2, T))(B2), B2, B, 2.0, 3.0) ≈ 2.0*B2*B + 3.0*B2

        @test mul!(similar(B), B, Bu)::typeof(B) == B*Bu
        @test mul!(similar(B), Bu, B)::typeof(B) == Bu*B
        @test mul!(similar(Bu), Bu, Bu)::typeof(Bu) == Bu*Bu
        @test mul!(similar(B, T), B, Bu2) ≈ B*Bu2
        @test mul!(similar(B, T), Bu2, B) ≈ Bu2*B
    end
end

@testset "indexing partly initialized matrices" begin
    M = Matrix{BigFloat}(undef, 2, 2)
    U = UpperTriangular(M)
    @test iszero(U[2,1])
    L = LowerTriangular(M)
    @test iszero(L[1,2])
end

@testset "special printing of Lower/UpperTriangular" begin
    @test occursin(r"3×3 (LinearAlgebra\.)?LowerTriangular{Int64, Matrix{Int64}}:\n 2  ⋅  ⋅\n 2  2  ⋅\n 2  2  2",
                   sprint(show, MIME"text/plain"(), LowerTriangular(2ones(Int64,3,3))))
    @test occursin(r"3×3 (LinearAlgebra\.)?UnitLowerTriangular{Int64, Matrix{Int64}}:\n 1  ⋅  ⋅\n 2  1  ⋅\n 2  2  1",
                   sprint(show, MIME"text/plain"(), UnitLowerTriangular(2ones(Int64,3,3))))
    @test occursin(r"3×3 (LinearAlgebra\.)?UpperTriangular{Int64, Matrix{Int64}}:\n 2  2  2\n ⋅  2  2\n ⋅  ⋅  2",
                   sprint(show, MIME"text/plain"(), UpperTriangular(2ones(Int64,3,3))))
    @test occursin(r"3×3 (LinearAlgebra\.)?UnitUpperTriangular{Int64, Matrix{Int64}}:\n 1  2  2\n ⋅  1  2\n ⋅  ⋅  1",
                   sprint(show, MIME"text/plain"(), UnitUpperTriangular(2ones(Int64,3,3))))

    # don't access non-structural elements while displaying
    M = Matrix{BigFloat}(undef, 2, 2)
    @test sprint(show, UpperTriangular(M)) == "BigFloat[#undef #undef; 0.0 #undef]"
    @test sprint(show, LowerTriangular(M)) == "BigFloat[#undef 0.0; #undef #undef]"
end

@testset "adjoint/transpose triangular/vector multiplication" begin
    for elty in (Float64, ComplexF64), trity in (UpperTriangular, LowerTriangular)
        A1 = trity(rand(elty, 1, 1))
        b1 = rand(elty, 1)
        A4 = trity(rand(elty, 4, 4))
        b4 = rand(elty, 4)
        @test A1 * b1' ≈ Matrix(A1) * b1'
        @test_throws DimensionMismatch A4 * b4'
        @test A1 * transpose(b1) ≈ Matrix(A1) * transpose(b1)
        @test_throws DimensionMismatch A4 * transpose(b4)
        @test A1' * b1' ≈ Matrix(A1') * b1'
        @test_throws DimensionMismatch A4' * b4'
        @test A1' * transpose(b1) ≈  Matrix(A1') * transpose(b1)
        @test_throws DimensionMismatch A4' * transpose(b4)
        @test transpose(A1) * transpose(b1) ≈  Matrix(transpose(A1)) * transpose(b1)
        @test_throws DimensionMismatch transpose(A4) * transpose(b4)
        @test transpose(A1) * b1' ≈ Matrix(transpose(A1)) * b1'
        @test_throws DimensionMismatch transpose(A4) * b4'
        @test b1' * transpose(A1) ≈ b1' * Matrix(transpose(A1))
        @test b4' * transpose(A4) ≈ b4' * Matrix(transpose(A4))
        @test transpose(b1) * A1' ≈ transpose(b1) * Matrix(A1')
        @test transpose(b4) * A4' ≈ transpose(b4) * Matrix(A4')
    end
end

@testset "cond of empty triangular matrices" for T in (Float64, ComplexF64),
        tri in (UpperTriangular, LowerTriangular, UnitUpperTriangular, UnitLowerTriangular)
    A = tri(zeros(T, 0, 0))
    for p in (1, 2, Inf)
        @test cond(A, p) === cond(Matrix(A), p)
    end
    @test_throws ArgumentError cond(A, 3)
end

@testset "Error condition for powm" begin
    A = UpperTriangular(rand(ComplexF64, 10, 10))
    @test_throws ArgumentError LinearAlgebra.powm!(A, 2.2)
    A = LowerTriangular(rand(ComplexF64, 10, 10))
    At = copy(transpose(A))
    p = rand()
    @test LinearAlgebra.powm(A, p) == transpose(LinearAlgebra.powm!(At, p))
    @test_throws ArgumentError LinearAlgebra.powm(A, 2.2)
end

# Issue 35058
let A = [0.9999999999999998 4.649058915617843e-16 -1.3149405273715513e-16 9.9959579317056e-17; -8.326672684688674e-16 1.0000000000000004 2.9280733590254494e-16 -2.9993900031619594e-16; 9.43689570931383e-16 -1.339206523454095e-15 1.0000000000000007 -8.550505126287743e-16; -6.245004513516506e-16 -2.0122792321330962e-16 1.183061278035052e-16 1.0000000000000002],
    B = [0.09648289218436859 0.023497875751503007 0.0 0.0; 0.023497875751503007 0.045787575150300804 0.0 0.0; 0.0 0.0 0.0 0.0; 0.0 0.0 0.0 0.0]
    @test sqrt(A*B*A')^2 ≈ A*B*A'
end

@testset "one and oneunit for triangular" begin
    m = rand(4,4)
    function test_one_oneunit_triangular(a)
        b = Matrix(a)
        @test (@inferred a^1) == b^1
        @test (@inferred a^-1) ≈ b^-1
        @test one(a) == one(b)
        @test one(a)*a == a
        @test a*one(a) == a
        @test oneunit(a) == oneunit(b)
        @test oneunit(a) isa typeof(a)
    end
    for T in [UpperTriangular, LowerTriangular, UnitUpperTriangular, UnitLowerTriangular]
        a = T(m)
        test_one_oneunit_triangular(a)
    end
    # more complicated examples
    b = UpperTriangular(LowerTriangular(m))
    test_one_oneunit_triangular(b)
    c = UpperTriangular(Diagonal(rand(2)))
    test_one_oneunit_triangular(c)
end

@testset "LowerTriangular(Diagonal(...)) and friends (issue #28869)" begin
    for elty in (Float32, Float64, BigFloat, ComplexF32, ComplexF64, Complex{BigFloat}, Int)
        V = elty ≡ Int ? rand(1:10, 5) : elty.(randn(5))
        D = Diagonal(V)
        for dty in (UpperTriangular, LowerTriangular)
            A = dty(D)
            @test A * A' == D * D'
        end
    end
end

@testset "tril!/triu! for non-bitstype matrices" begin
    @testset "numeric" begin
        M = Matrix{BigFloat}(undef, 3, 3)
        tril!(M)
        L = LowerTriangular(ones(3,3))
        copytrito!(M, L, 'L')
        @test M == L

        M = Matrix{BigFloat}(undef, 3, 3)
        triu!(M)
        U = UpperTriangular(ones(3,3))
        copytrito!(M, U, 'U')
        @test M == U
    end
    @testset "array elements" begin
        M = fill(ones(2,2), 4, 4)
        tril!(M)
        L = LowerTriangular(fill(fill(2,2,2),4,4))
        copytrito!(M, L, 'L')
        @test M == L

        M = fill(ones(2,2), 4, 4)
        triu!(M)
        U = UpperTriangular(fill(fill(2,2,2),4,4))
        copytrito!(M, U, 'U')
        @test M == U
    end
end

@testset "avoid matmul ambiguities with ::MyMatrix * ::AbstractMatrix" begin
    A = [i+j for i in 1:2, j in 1:2]
    S = SizedArrays.SizedArray{(2,2)}(A)
    U = UpperTriangular(ones(2,2))
    @test S * U == A * U
    @test U * S == U * A
    C1, C2 = zeros(2,2), zeros(2,2)
    @test mul!(C1, S, U) == mul!(C2, A, U)
    @test mul!(C1, S, U, 1, 2) == mul!(C2, A, U, 1 ,2)
    @test mul!(C1, U, S) == mul!(C2, U, A)
    @test mul!(C1, U, S, 1, 2) == mul!(C2, U, A, 1 ,2)

    v = [i for i in 1:2]
    sv = SizedArrays.SizedArray{(2,)}(v)
    @test U * sv == U * v
    C1, C2 = zeros(2), zeros(2)
    @test mul!(C1, U, sv) == mul!(C2, U, v)
    @test mul!(C1, U, sv, 1, 2) == mul!(C2, U, v, 1 ,2)
end

@testset "custom axes" begin
    SZA = SizedArrays.SizedArray{(2,2)}([1 2; 3 4])
    for T in (UpperTriangular, LowerTriangular, UnitUpperTriangular, UnitLowerTriangular)
        S = T(SZA)
        r = SizedArrays.SOneTo(2)
        @test axes(S) === (r,r)
    end
end

@testset "immutable and non-strided parent" begin
    F = FillArrays.Fill(2, (4,4))
    for UT in (UnitUpperTriangular, UnitLowerTriangular)
        U = UT(F)
        @test -U == -Array(U)
    end

    F = FillArrays.Fill(3im, (4,4))
    for U in (UnitUpperTriangular(F), UnitLowerTriangular(F))
        @test imag(F) == imag(collect(F))
    end

    @testset "copyto!" begin
        for T in (UpperTriangular, LowerTriangular, UnitUpperTriangular, UnitLowerTriangular)
            @test Matrix(T(F)) == T(F)
        end
        @test copyto!(zeros(eltype(F), length(F)), UpperTriangular(F)) == vec(UpperTriangular(F))
    end
end

@testset "error paths" begin
    A = zeros(1,1); B = zeros(2,2)
    @testset "inplace mul scaling with incompatible sizes" begin
        for T in (UpperTriangular, LowerTriangular, UnitUpperTriangular, UnitLowerTriangular)
            @test_throws DimensionMismatch mul!(T(A), T(B), 3)
            @test_throws DimensionMismatch mul!(T(A), 3, T(B))
        end
    end
    @testset "copyto with incompatible sizes" begin
        for T in (UpperTriangular, LowerTriangular, UnitUpperTriangular, UnitLowerTriangular)
            @test_throws BoundsError copyto!(T(A), T(B))
        end
    end
end

@testset "uppertriangular/lowertriangular" begin
    M = rand(2,2)
    @test LinearAlgebra.uppertriangular(M) === UpperTriangular(M)
    @test LinearAlgebra.lowertriangular(M) === LowerTriangular(M)
    @test LinearAlgebra.uppertriangular(UnitUpperTriangular(M)) === UnitUpperTriangular(M)
    @test LinearAlgebra.lowertriangular(UnitLowerTriangular(M)) === UnitLowerTriangular(M)
end

@testset "arithmetic with partly uninitialized matrices" begin
    @testset "$(typeof(A))" for A in (Matrix{BigFloat}(undef,2,2), Matrix{Complex{BigFloat}}(undef,2,2)')
        A[2,1] = eltype(A) <: Complex ? 4 + 3im : 4
        B = Matrix{eltype(A)}(undef, size(A))
        for MT in (LowerTriangular, UnitLowerTriangular)
            if MT == LowerTriangular
                A[1,1] = A[2,2] = eltype(A) <: Complex ? 4 + 3im : 4
            end
            L = MT(A)
            B .= 0
            copyto!(B, L)
            @test copy(L) == B
            @test L * 2 == 2 * L == 2B
            @test L/2 == B/2
            @test 2\L == 2\B
            @test real(L) == real(B)
            @test imag(L) == imag(B)
            if MT == LowerTriangular
                @test isa(kron(L,L), MT)
            end
            @test kron(L,L) == kron(B,B)
            @test transpose!(MT(copy(A))) == transpose(L) broken=!(A isa Matrix)
            @test adjoint!(MT(copy(A))) == adjoint(L) broken=!(A isa Matrix)
        end
    end

    @testset "$(typeof(A))" for A in (Matrix{BigFloat}(undef,2,2), Matrix{Complex{BigFloat}}(undef,2,2)')
        A[1,2] = eltype(A) <: Complex ? 4 + 3im : 4
        B = Matrix{eltype(A)}(undef, size(A))
        for MT in (UpperTriangular, UnitUpperTriangular)
            if MT == UpperTriangular
                A[1,1] = A[2,2] = eltype(A) <: Complex ? 4 + 3im : 4
            end
            U = MT(A)
            B .= 0
            copyto!(B, U)
            @test copy(U) == B
            @test U * 2 == 2 * U == 2B
            @test U/2 == B/2
            @test 2\U == 2\B
            @test real(U) == real(B)
            @test imag(U) == imag(B)
            if MT == UpperTriangular
                @test isa(kron(U,U), MT)
            end
            @test kron(U,U) == kron(B,B)
            @test transpose!(MT(copy(A))) == transpose(U) broken=!(A isa Matrix)
            @test adjoint!(MT(copy(A))) == adjoint(U) broken=!(A isa Matrix)
        end
    end
end

@testset "kron with triangular matrices of matrices" begin
    for T in (UpperTriangular, LowerTriangular)
        t = T(fill(ones(2,2), 2, 2))
        m = Matrix(t)
        @test isa(kron(t,t), T)
        @test kron(t, t) ≈ kron(m, m)
    end
end

@testset "kron with triangular matrices of mixed eltypes" begin
    for T in (UpperTriangular, LowerTriangular)
        U = T(Matrix{Union{Missing,Int}}(fill(2, 2, 2)))
        U[1, 1] = missing
        @test kron(U, U)[2, 3] == 0
        @test kron(U, U)[3, 2] == 0
    end
end

@testset "copyto! tests" begin
    @testset "copyto! with aliasing (#39460)" begin
        M = Matrix(reshape(1:36, 6, 6))
        @testset for T in (UpperTriangular, LowerTriangular, UnitUpperTriangular, UnitLowerTriangular)
            A = T(view(M, 1:5, 1:5))
            A2 = copy(A)
            B = T(view(M, 2:6, 2:6))
            @test copyto!(B, A) == A2
        end
        # a wrapper of the adjoint of the destination, whose diagonal is conjugated
        M = [1+2im 3im; 4 5-6im]
        for T in (UpperTriangular, LowerTriangular)
            A = copy(M)
            @test copyto!(A, T(A')) == T(M')
        end
    end

    @testset "copyto! with different matrix types" begin
        M1 = Matrix(reshape(1:36, 6, 6))
        M2 = similar(M1)
        # these copies always work
        @testset for (Tdest, Tsrc) in (
                            (UpperTriangular, UnitUpperTriangular),
                            (UpperTriangular, UpperTriangular),
                            (LowerTriangular, UnitLowerTriangular),
                            (LowerTriangular, LowerTriangular),
                            (UnitUpperTriangular, UnitUpperTriangular),
                            (UnitLowerTriangular, UnitLowerTriangular)
                        )

            M2 .= 0
            copyto!(Tdest(M2), Tsrc(M1))
            @test Tdest(M2) == Tsrc(M1)
        end
        # these copies only work if the source has a unit diagonal
        M3 = copy(M1)
        M3[diagind(M3)] .= 1
        @testset for (Tdest, Tsrc) in (
                            (UnitUpperTriangular, UpperTriangular),
                            (UnitLowerTriangular, LowerTriangular),
                        )

            M2 .= 0
            copyto!(Tdest(M2), Tsrc(M3))
            @test Tdest(M2) == Tsrc(M3)
            @test_throws ArgumentError copyto!(Tdest(M2), Tsrc(M1))
        end
        # these copies work even when the parent of the source isn't initialized along the diagonal
        @testset for (T, TU) in ((UpperTriangular, UnitUpperTriangular),
                                    (LowerTriangular, UnitLowerTriangular))
            M1 = Matrix{BigFloat}(undef, 3, 3)
            M2 = similar(M1)
            if TU == UnitUpperTriangular
                M1[1,2] = M1[1,3] = M1[2,3] = 2
            else
                M1[2,1] = M1[3,1] = M1[3,2] = 2
            end
            for TD in (T, TU)
                M2 .= 0
                copyto!(T(M2), TU(M1))
                @test T(M2) == TU(M1)
            end
        end
    end

    @testset "copyto! with different sizes" begin
        Ap = zeros(3,3)
        Bp = rand(2,2)
        @testset for T in (UpperTriangular, LowerTriangular, UnitUpperTriangular, UnitLowerTriangular)
            A = T(Ap)
            B = T(Bp)
            @test_throws ArgumentError copyto!(A, B)
        end
        @testset "error message" begin
            A = UpperTriangular(Ap)
            B = UpperTriangular(Bp)
            @test_throws "cannot set index (3, 1) in the lower triangular part" copyto!(A, B)

            A = LowerTriangular(Ap)
            B = LowerTriangular(Bp)
            @test_throws "cannot set index (1, 2) in the upper triangular part" copyto!(A, B)
        end
    end

    @testset "partly initialized unit triangular" begin
        for T in (UnitUpperTriangular, UnitLowerTriangular)
            isupper = T == UnitUpperTriangular
            M = Matrix{BigFloat}(undef, 2, 2)
            M[1+!isupper,1+isupper] = 3
            U = T(GenericArray(M))
            @test copyto!(similar(M), U) == U
        end
    end
end

@testset "getindex with Integers" begin
    M = reshape(1:4,2,2)
    for Ttype in (UpperTriangular, UnitUpperTriangular)
        T = Ttype(M)
        @test_throws "invalid index" T[2, true]
        @test T[1,2] == T[Int8(1),UInt16(2)] == T[big(1), Int16(2)]
    end
    for Ttype in (LowerTriangular, UnitLowerTriangular)
        T = Ttype(M)
        @test_throws "invalid index" T[true, 2]
        @test T[2,1] == T[Int8(2),UInt16(1)] == T[big(2), Int16(1)]
    end
end

@testset "type-stable eigvecs" begin
    D = Float64[1 0; 0 2]
    V = @inferred eigvecs(UpperTriangular(D))
    @test V == Diagonal([1, 1])
end

@testset "preserve structure in scaling by NaN" begin
    M = rand(Int8,2,2)
    for (Ts, TD) in (((UpperTriangular, UnitUpperTriangular), UpperTriangular),
                    ((LowerTriangular, UnitLowerTriangular), LowerTriangular))
        for T in Ts
            U = T(M)
            for V in (U * NaN, NaN * U, U / NaN, NaN \ U)
                @test V isa TD{Float64, Matrix{Float64}}
                @test all(isnan, diag(V))
            end
        end
    end
end

@testset "generic product of triangular matrices with an infinite entry" begin
    # the infinite entry meets the zeros of the right factor, as in the dense product
    M = [2.0 1 Inf; 0 3 1; 0 0 4]
    N = [1.0 2 3; 0 1 2; 0 0 1]
    for A in (UpperTriangular(big.(M)), LowerTriangular(big.(copy(M')))')
        @test isnan.(A * UpperTriangular(big.(N))) == isnan.(triu(M) * triu(N))
    end
end

@testset "generic product of a triangular matrix and its adjoint or transpose" begin
    M = [1/3 0 0 0; 2/7 3/11 0 0; 5/13 1/17 4/19 0; 3/23 7/29 2/31 5/37]
    L = LowerTriangular(ImmutableArray(M))
    @test ishermitian(L * L')
    Z = LowerTriangular(Complex{BigFloat}.(reshape(1:16, 4, 4) .// 7 .+ im .* reshape(16:-1:1, 4, 4) .// 3))
    MZ = Matrix(Z)
    @test Z * transpose(Z) ≈ MZ * transpose(MZ)
    @test issymmetric(Z * transpose(Z))
    # quaternions do not commute, so the product with the transpose is not symmetric
    Q = UpperTriangular([Quaternion(1.0, 2.0, 3.0, 4.0) Quaternion(0.5, -1.0, 2.0, 0.0); 0 Quaternion(2.0, 0.0, -1.0, 3.0)])
    MQ = Matrix(Q)
    @test Q * transpose(Q) ≈ MQ * transpose(MQ)
    # the same triangle of the same array, but not adjoints of each other
    P = ImmutableArray(copy(M'))
    U, V = UpperTriangular(P), UnitLowerTriangular(P')
    @test U * V ≈ Matrix(U) * Matrix(V)
    # an infinite entry meets the zeros of the other factor, as in the dense product
    X = UpperTriangular(big.([2.0 1 Inf 1; 0 3 1 2; 0 0 4 1; 0 0 0 5]))
    @test isnan((X * X')[1, 4])
end

@testset "eigvecs for AbstractTriangular" begin
    S = SizedArrays.SizedArray{(3,3)}(reshape(1:9,3,3))
    for T in (UpperTriangular, UnitUpperTriangular,
                LowerTriangular, UnitLowerTriangular)
        U = T(S)
        V = eigvecs(U)
        λ = eigvals(U)
        @test U * V ≈ V * Diagonal(λ)
        @test all(v -> norm(v) ≈ 1, eachcol(V))

        MU = MyTriangular(U)
        V = eigvecs(U)
        λ = eigvals(U)
        @test MU * V ≈ V * Diagonal(λ)
    end
end

@testset "(l/r)mul! and (l/r)div! for generic triangular" begin
    @testset for T in (UpperTriangular, LowerTriangular, UnitUpperTriangular, UnitLowerTriangular)
        M = MyTriangular(T(rand(4,4)))
        D = Diagonal(randn(4))
        A = rand(4,4)
        Ac = similar(A)
        @testset "lmul!" begin
            Ac .= A
            lmul!(M, Ac)
            @test Ac ≈ M * A
        end
        @testset "rmul!" begin
            Ac .= A
            rmul!(Ac, M)
            @test Ac ≈ A * M
        end
        @testset "ldiv!" begin
            Ac .= A
            ldiv!(M, Ac)
            @test Ac ≈ M \ A
        end
        @testset "rdiv!" begin
            Ac .= A
            rdiv!(Ac, M)
            @test Ac ≈ A / M
        end
        @testset "diagonal mul" begin
            @test D * M ≈ D * M.data
            @test M * D ≈ M.data * D
        end
    end
end

@testset "istriu/istril forwards to parent" begin
    n = 3
    @testset "$(nameof(typeof(M)))" for M in Any[Tridiagonal(rand(n-1), rand(n), rand(n-1)),
                Tridiagonal(zeros(n-1), zeros(n), zeros(n-1)),
                Diagonal(randn(n)),
                Diagonal(zeros(n)),
                rand(n,n), zeros(n,n), diagm(1=>1:n-1), diagm(-2=>1:n-2),
                Bidiagonal(zeros(n), ones(n-1), :L),
                Bidiagonal(zeros(n), ones(n-1), :U),
                SymTridiagonal(zeros(n), ones(n-1)),
                Tridiagonal(ones(n-1), zeros(n), zeros(n-1)),
                Tridiagonal(zeros(n-1), zeros(n), ones(n-1))
                ]
        @testset for TriT in (UpperTriangular, UnitUpperTriangular, LowerTriangular, UnitLowerTriangular)
            U = TriT(M)
            A = Array(U)
            @testset for k in -n:n
                @test istriu(U, k) == istriu(A, k)
                @test istril(U, k) == istril(A, k)
            end
        end
    end
    z = zeros(n,n)
    @testset for TriT in (UpperTriangular, UnitUpperTriangular, LowerTriangular, UnitLowerTriangular)
        P = Matrix{BigFloat}(undef, n, n)
        copytrito!(P, z, TriT <: Union{UpperTriangular, UnitUpperTriangular} ? 'U' : 'L')
        U = TriT(P)
        A = Array(U)
        @testset for k in -n:n
            @test istriu(U, k) == istriu(A, k)
            @test istril(U, k) == istril(A, k)
        end
    end

    @testset "partly initialized in unit triangular" begin
        for (T, f) in ((UnitUpperTriangular, istril), (UnitLowerTriangular, istriu))
            A = Matrix{BigFloat}(undef, 2, 2)
            isupper = T === UnitUpperTriangular
            A[1+!isupper, 1+isupper] = 3
            UU = T(A)
            UUA = Array(UU)
            for k in -size(A,1):size(A,2)
                @test f(UU, k) == f(UUA, k)
            end
        end
    end

    @testset "Union eltype" begin
        M = Matrix{Union{Int,Missing}}(missing,2,2)
        U = triu(M)
        @test iszero(U[2,1])
        U = tril(M)
        @test iszero(U[1,2])
    end
end

@testset "indexing with a BandIndex" begin
    # these tests should succeed even if the linear index along
    # the band isn't a constant, or type-inferred at all
    M = rand(Int,2,2)
    f(A,j, v::Val{n}) where {n} = Val(A[BandIndex(n,j)])
    function common_tests(M, ind)
        j = ind[]
        @test @inferred(f(UpperTriangular(M), j, Val(-1))) == Val(0)
        @test @inferred(f(UnitUpperTriangular(M), j, Val(-1))) == Val(0)
        @test @inferred(f(UnitUpperTriangular(M), j, Val(0))) == Val(1)
        @test @inferred(f(LowerTriangular(M), j, Val(1))) == Val(0)
        @test @inferred(f(UnitLowerTriangular(M), j, Val(1))) == Val(0)
        @test @inferred(f(UnitLowerTriangular(M), j, Val(0))) == Val(1)
    end
    common_tests(M, Any[1])

    M = Diagonal([1,2])
    common_tests(M, Any[1])
    # extra tests for banded structure of the parent
    for T in (UpperTriangular, UnitUpperTriangular)
        @test @inferred(f(T(M), 1, Val(1))) == Val(0)
    end
    for T in (LowerTriangular, UnitLowerTriangular)
        @test @inferred(f(T(M), 1, Val(-1))) == Val(0)
    end

    M = Tridiagonal([1,2], [1,2,3], [1,2])
    common_tests(M, Any[1])
    for T in (UpperTriangular, UnitUpperTriangular)
        @test @inferred(f(T(M), 1, Val(2))) == Val(0)
    end
    for T in (LowerTriangular, UnitLowerTriangular)
        @test @inferred(f(T(M), 1, Val(-2))) == Val(0)
    end
end

@testset "indexing uses diagzero" begin
    @testset "block matrix" begin
        M = reshape([zeros(2,2), zeros(4,2), zeros(2,3), zeros(4,3)],2,2)
        U = UpperTriangular(M)
        @test [size(x) for x in U] == [size(x) for x in M]
    end
    @testset "Union eltype" begin
        M = Matrix{Union{Int,Missing}}(missing,4,4)
        U = UpperTriangular(M)
        @test iszero(U[3,1])
    end
end

@testset "addition/subtraction of mixed triangular" begin
    for A in (Hermitian(rand(4, 4)), Diagonal(rand(5)))
        for T in (UpperTriangular, LowerTriangular,
                UnitUpperTriangular, UnitLowerTriangular)
            B = T(A)
            M = Matrix(B)
            R = B - B'
            if A isa Diagonal
                @test R isa Diagonal
            end
            @test R == M - M'
            R = B + B'
            if A isa Diagonal
                @test R isa Diagonal
            end
            @test R == M + M'
            C = MyTriangular(B)
            @test C - C' == M - M'
            @test C + C' == M + M'
        end
    end
    @testset "unfilled parent" begin
        @testset for T in (UpperTriangular, LowerTriangular,
                UnitUpperTriangular, UnitLowerTriangular)
            F = Matrix{BigFloat}(undef, 2, 2)
            B = T(F)
            isupper = B isa Union{UpperTriangular, UnitUpperTriangular}
            B[1+!isupper, 1+isupper] = 2
            if !(B isa Union{UnitUpperTriangular, UnitLowerTriangular})
                B[1,1] = B[2,2] = 3
            end
            M = Matrix(B)
            @test B - B' == M - M'
            @test B + B' == M + M'
            @test B - copy(B') == M - M'
            @test B + copy(B') == M + M'
            C = MyTriangular(B)
            @test C - C' == M - M'
            @test C + C' == M + M'
        end
    end
end

@testset "log_quasitriu with internal scaling s=0 (issue #54833)" begin
    M = [0.9949357359852791 -0.015567763143324862 -0.09091193493947397 -0.03994428739762443 0.07338356301650806;
    0.011813655598647289 0.9968988574699793 -0.06204555000202496 0.04694097614450692 0.09028834462782365;
    0.092737943594701 0.059546719185135925 0.9935850721633324 0.025348893985651405 -0.018530261590167685;
    0.0369187299165628 -0.04903571106913449 -0.025962938675946543 0.9977767446862031 0.12901494726320517;
    0.0 0.0 0.0 0.0 1.0]

    @test exp(log(M)) ≈ M
end

@testset "copytrito!" begin
    for T in (UpperTriangular, LowerTriangular)
        M = Matrix{BigFloat}(undef, 2, 2)
        M[1,1] = M[2,2] = 3
        U = T(M)
        isupper = U isa UpperTriangular
        M[1+!isupper, 1+isupper] = 4
        uplo, loup = U isa UpperTriangular ? ('U', 'L') : ('L', 'U' )
        @test copytrito!(similar(U), U, uplo) == U
        @test copytrito!(zero(M), U, uplo) == U
        @test copytrito!(similar(U), Array(U), uplo) == U
        @test copytrito!(zero(U), U, loup) == Diagonal(U)
        @test copytrito!(similar(U), MyTriangular(U), uplo) == U
        @test copytrito!(zero(M), MyTriangular(U), uplo) == U
        Ubig = T(similar(M, (3,3)))
        copytrito!(Ubig, U, uplo)
        @test Ubig[axes(U)...] == U
    end
end

@testset "(l/r)mul! and (l/r)div! for non-contiguous arrays" begin
    U = UpperTriangular(reshape(collect(3:27.0),5,5))
    b = float.(1:10)
    b2 = copy(b); b2v = view(b2, 1:2:9); b2vc = copy(b2v)
    @test lmul!(U, b2v) == lmul!(U, b2vc)
    b2 = copy(b); b2v = view(b2, 1:2:9); b2vc = copy(b2v)
    @test ldiv!(U, b2v) ≈ ldiv!(U, b2vc)
    B = float.(collect(reshape(1:100, 10,10)))
    B2 = copy(B); B2v = view(B2, 1:2:9, 1:5); B2vc = copy(B2v)
    @test lmul!(U, B2v) == lmul!(U, B2vc)
    B2 = copy(B); B2v = view(B2, 1:2:9, 1:5); B2vc = copy(B2v)
    @test rmul!(B2v, U) == rmul!(B2vc, U)
    B2 = copy(B); B2v = view(B2, 1:2:9, 1:5); B2vc = copy(B2v)
    @test ldiv!(U, B2v) ≈ ldiv!(U, B2vc)
    B2 = copy(B); B2v = view(B2, 1:2:9, 1:5); B2vc = copy(B2v)
    @test rdiv!(B2v, U) ≈ rdiv!(B2vc, U)
end

@testset "triangular matrices with non-contiguous or negatively strided parents" for T in (Float64, ComplexF64, (@static COMPREHENSIVE ? (Float32, ComplexF32) : ())...)
    n = 5
    # views equal to M, with stride(·, 1) == 2 or with stride(·, 2) < 0, respectively
    rowstep(M) = (P = zeros(T, 2size(M, 1), size(M, 2)); P[1:2:end, :] = M; view(P, 1:2:size(P, 1), :))
    colrev(M) = (P = zeros(T, size(M)); P[:, end:-1:1] = M; view(P, :, size(P, 2):-1:1))
    M = rand(T, n, n) + n*I
    b, B = rand(T, n), rand(T, n, n)
    @testset for fM in (rowstep, colrev), t in (UpperTriangular, LowerTriangular, UnitUpperTriangular, UnitLowerTriangular), op in (identity, transpose, adjoint)
        A, Ad = op(t(fM(M))), op(t(M))
        @test A * b ≈ Ad * b
        @test A \ b ≈ Ad \ b
        @test A * B ≈ Ad * B
        @test A \ B ≈ Ad \ B
        @test B * A ≈ B * Ad
        @test B / A ≈ B / Ad
        # the destination may also be incompatible with BLAS
        @test mul!(colrev(zero(B)), A, B) ≈ Ad * B
        @test mul!(colrev(zero(B)), B, A) ≈ B * Ad
        @test ldiv!(colrev(zero(B)), A, B) ≈ Ad \ B
        @test lmul!(A, colrev(B)) ≈ Ad * B
        @test rmul!(colrev(B), A) ≈ B * Ad
        @test ldiv!(A, colrev(B)) ≈ Ad \ B
        @test rdiv!(colrev(B), A) ≈ B / Ad
        if T <: Complex
            # a real operand is copied into the complex destination, so this also
            # dispatches to the methods that call BLAS
            br, Br = real(b), real(B)
            @test A * br ≈ Ad * br
            @test A \ br ≈ Ad \ br
            @test A * Br ≈ Ad * Br
            @test A \ Br ≈ Ad \ Br
            @test Br * A ≈ Br * Ad
            @test Br / A ≈ Br / Ad
        end
    end
end

@testset "error messages in matmul with mismatched matrix sizes" begin
    for T in (Int, Float64)
        A = UpperTriangular(ones(T,2,2))
        B = ones(T,3,3)
        C = similar(B)
        @test_throws "incompatible dimensions for matrix multiplication" mul!(C, A, B)
        @test_throws "incompatible dimensions for matrix multiplication" mul!(C, B, A)
        B = Array(A)
        C = similar(B, (4,4))
        @test_throws "incompatible destination size" mul!(C, A, B)
        @test_throws "incompatible destination size" mul!(C, B, A)
    end
end

@testset "block unit triangular scaling" begin
    m = SizedArrays.SizedArray{(2,2)}([1 2; 3 4])
    U = UnitUpperTriangular(fill(m, 4, 4))
    M = Matrix{eltype(U)}(U)
    @test U/2 == M/2
    @test 2\U == 2\M
    @test U*2 == M*2
    @test 2*U == 2*M

    U2 = copy(U)
    @test rmul!(U, 1) == U2
    @test lmul!(1, U) == U2
end

@testset "scaling partly initialized unit triangular" begin
    for T in (UnitUpperTriangular, UnitLowerTriangular)
        isupper = T == UnitUpperTriangular
        M = Matrix{BigFloat}(undef,2,2)
        M[1+!isupper, 1+isupper] = 3
        U = T(M)
        C = Matrix(U)
        @test U * 2 == C * 2
        @test 2 * U == 2 * C
        @test U / 2 == C / 2
        @test 2 \ U == 2 \ C
    end
end

@testset "indexing checks" begin
    P = [1 2; 3 4]
    @testset "getindex" begin
        U = UnitUpperTriangular(P)
        @test_throws BoundsError U[0,0]
        @test_throws BoundsError U[1,0]
        @test_throws BoundsError U[BandIndex(0,0)]
        @test_throws BoundsError U[BandIndex(-1,0)]

        U = UpperTriangular(P)
        @test_throws BoundsError U[1,0]
        @test_throws BoundsError U[BandIndex(-1,0)]

        L = UnitLowerTriangular(P)
        @test_throws BoundsError L[0,0]
        @test_throws BoundsError L[0,1]
        @test_throws BoundsError U[BandIndex(0,0)]
        @test_throws BoundsError U[BandIndex(1,0)]

        L = LowerTriangular(P)
        @test_throws BoundsError L[0,1]
        @test_throws BoundsError L[BandIndex(1,0)]
    end
    @testset "setindex!" begin
        A = SizedArrays.SizedArray{(2,2)}(P)
        M = fill(A, 2, 2)
        U = UnitUpperTriangular(M)
        @test_throws "Cannot `convert` an object of type $Int" U[1,1] = 1
        non_unit_msg = "cannot set index $((1,1)) on the diagonal of a UnitUpperTriangular matrix to a non-unit value"
        @test_throws non_unit_msg U[1,1] = A
        L = UnitLowerTriangular(M)
        @test_throws "Cannot `convert` an object of type $Int" L[1,1] = 1
        non_unit_msg = "cannot set index $((1,1)) on the diagonal of a UnitLowerTriangular matrix to a non-unit value"
        @test_throws non_unit_msg L[1,1] = A

        for UT in (UnitUpperTriangular, UpperTriangular)
            U = UT(M)
            @test_throws "Cannot `convert` an object of type $Int" U[2,1] = 0
        end
        for LT in (UnitLowerTriangular, LowerTriangular)
            L = LT(M)
            @test_throws "Cannot `convert` an object of type $Int" L[1,2] = 0
        end

        U = UnitUpperTriangular(P)
        @test_throws BoundsError U[0,0] = 1
        @test_throws BoundsError U[1,0] = 0

        U = UpperTriangular(P)
        @test_throws BoundsError U[1,0] = 0

        L = UnitLowerTriangular(P)
        @test_throws BoundsError L[0,0] = 1
        @test_throws BoundsError L[0,1] = 0

        L = LowerTriangular(P)
        @test_throws BoundsError L[0,1] = 0
    end
end

@testset "unit triangular l/rdiv!" begin
    A = rand(3,3)
    @testset for (UT,T) in ((UnitUpperTriangular, UpperTriangular),
                            (UnitLowerTriangular, LowerTriangular))
        UnitTri = UT(A)
        Tri = T(LinearAlgebra.full(UnitTri))
        @test 2 \ UnitTri ≈ 2 \ Tri
        @test UnitTri / 2 ≈ Tri / 2
    end
end

@testset "fillband!" begin
    @testset for TT in (UpperTriangular, UnitUpperTriangular)
        U = TT(zeros(4,4))
        @test_throws ArgumentError LinearAlgebra.fillband!(U, 1, -1, 1)
        if U isa UnitUpperTriangular
            @test_throws ArgumentError LinearAlgebra.fillband!(U, 2, 0, 1)
        end
        # check that the error paths do not mutate the array
        if U isa UpperTriangular
            @test iszero(U)
        end

        LinearAlgebra.fillband!(U, 1, 0, 1)
        @test all(==(1), diagview(U,0))
        @test all(==(1), diagview(U,1))
        @test all(==(0), diagview(U,2))

        LinearAlgebra.fillband!(U, 10, 1, 2)
        @test all(==(10), diagview(U,1))
        @test all(==(10), diagview(U,2))
        @test all(==(1), diagview(U,0))
        @test all(==(0), diagview(U,3))

        if U isa UpperTriangular
            LinearAlgebra.fillband!(U, 0, -5, 5)
            @test iszero(U)
        end

        U2 = copy(U)
        LinearAlgebra.fillband!(U, -10, 1, -2)
        @test U == U2
        LinearAlgebra.fillband!(U, -10, 10, 10)
        @test U == U2
    end
    @testset for TT in (LowerTriangular, UnitLowerTriangular)
        L = TT(zeros(4,4))
        @test_throws ArgumentError LinearAlgebra.fillband!(L, 1, -1, 1)
        if L isa UnitLowerTriangular
            @test_throws ArgumentError LinearAlgebra.fillband!(L, 2, -1, 0)
        end
        # check that the error paths do not mutate the array
        if L isa LowerTriangular
            @test iszero(L)
        end

        LinearAlgebra.fillband!(L, 1, -1, 0)
        @test all(==(1), diagview(L,0))
        @test all(==(1), diagview(L,-1))
        @test all(==(0), diagview(L,-2))

        LinearAlgebra.fillband!(L, 10, -2, -1)
        @test all(==(10), diagview(L,-1))
        @test all(==(10), diagview(L,-2))
        @test all(==(1), diagview(L,0))
        @test all(==(0), diagview(L,-3))

        if L isa LowerTriangular
            LinearAlgebra.fillband!(L, 0, -5, 5)
            @test iszero(L)
        end

        L2 = copy(L)
        LinearAlgebra.fillband!(L, -10, -1, -2)
        @test L == L2
        LinearAlgebra.fillband!(L, -10, -10, -10)
        @test L == L2
    end
end

@testset "zero for triangular matrices" begin
    A = rand(4, 4)
    @test zero(UpperTriangular(A)) isa UpperTriangular
    @test zero(LowerTriangular(A)) isa LowerTriangular
    @test iszero(zero(UpperTriangular(A)))
    @test iszero(zero(LowerTriangular(A)))
    @test zero(UnitUpperTriangular(A)) isa UpperTriangular
    @test zero(UnitLowerTriangular(A)) isa LowerTriangular
    @test iszero(zero(UnitUpperTriangular(A)))
    @test iszero(zero(UnitLowerTriangular(A)))
    @test iszero(diag(zero(UnitUpperTriangular(A))))
    @test iszero(diag(zero(UnitLowerTriangular(A))))

        # non-strided case: zero forwards to parent
    struct ZeroTestWrapTri{T} <: AbstractArray{T,2}
        parent::Matrix{T}
    end
    Base.size(A::ZeroTestWrapTri) = size(A.parent)
    Base.getindex(A::ZeroTestWrapTri, i, j) = A.parent[i,j]
    Base.zero(A::ZeroTestWrapTri) = ZeroTestWrapTri(zero(A.parent))

    for T in (UpperTriangular, LowerTriangular)
        Z = zero(T(ZeroTestWrapTri([1.0 2.0; 3.0 4.0])))
        @test Z isa T
        @test parent(Z) isa ZeroTestWrapTri
        @test iszero(Z)
    end
end

@testset "eigenvalue sorting" begin
    for T in (Float64, ComplexF64, Float16, ComplexF16)
        A = randn(T, 4, 4)
        for wrapper in (UpperTriangular, LowerTriangular, UnitUpperTriangular, UnitLowerTriangular)
            B = wrapper(A)
            @test eigvals(B; sortby=nothing) == diag(B)
            F = eigen(B)
            @test issorted(F.values, by=LinearAlgebra.eigsortby) #sort by default
            @test B * F.vectors ≈ F.vectors * Diagonal(F.values)
            @test F.values ≈ eigvals(B; sortby = LinearAlgebra.eigsortby)
            @test F.vectors ≈ eigvecs(B; sortby = LinearAlgebra.eigsortby)
        end
    end
end

@testset "generic division of triangular matrices with an infinite entry" begin
    # the infinite entry meets the zeros of the solution, as with a dense right hand side
    M = big.([2.0 Inf 1; 0 3 1; 0 0 4])
    U, V = UpperTriangular(M), UpperTriangular(big.([1.0 2 3; 0 1 2; 0 0 1]))
    MV = Matrix(V)
    for A in (U, transpose(LowerTriangular(copy(transpose(M)))))
        @test isnan.(A \ V) == isnan.(triu(A \ MV))
    end
    @test isnan.(V / U) == isnan.(triu(MV / U))
end

@testset "issue #1749: ldiv! with lazy adjoint/transpose parent" begin
    M = ComplexF64[1 2+3im 1im; 4-1im 5 2-im; 3+im 2im 7]
    b = ComplexF64[1, 2, 3]
    B = ComplexF64[1 4; 2 5; 3 6]
    for P in (transpose(M'), adjoint(transpose(M)), transpose(M), M')
        for W in (UpperTriangular, UnitUpperTriangular, LowerTriangular, UnitLowerTriangular)
            A = W(P)
            @test A \ b ≈ Matrix(A) \ b ≈ lu(Matrix(A)) \ b
            @test A \ B ≈ Matrix(A) \ B ≈ lu(Matrix(A)) \ B
        end
    end
end

@testset "block triangular matrices with blocks of variable size" begin
    # oneunit is not defined for the type of the blocks, so it is computed from the diagonal
    # blocks, and blocks, which need not be square, are stripped of units elementwise
    flat(B) = reduce(vcat, [reduce(hcat, [B[i,j] for j in axes(B, 2)]) for i in axes(B, 1)])
    block(m, n, i, j) = [(i == j && r == c ? 4.0 : 0.0) + (r + i) / (c + j) for r in 1:m, c in 1:n]
    @testset for sz in ((2, 2, 2), (1, 2, 3))
        A = [block(sz[i], sz[j], i, j) for i in 1:3, j in 1:3]
        B = [block(sz[i], 2, i, j) for i in 1:3, j in 1:2]
        Bt = [block(2, sz[j], i, j) for i in 1:2, j in 1:3]
        @testset for TT in (UpperTriangular, UnitUpperTriangular, LowerTriangular, UnitLowerTriangular), op in (identity, transpose, adjoint)
            unit = TT in (UnitUpperTriangular, UnitLowerTriangular)
            upper = TT in (UpperTriangular, UnitUpperTriangular)
            M = [i == j ? (unit ? Matrix(1.0I, sz[i], sz[i]) : A[i,j]) :
                 (upper ? i < j : i > j) ? A[i,j] : zeros(sz[i], sz[j]) for i in 1:3, j in 1:3]
            T, F = op(TT(A)), op(flat(M))
            @test flat(T * B) ≈ F * flat(B)
            @test flat(Bt * T) ≈ flat(Bt) * F
            @test flat(T \ B) ≈ F \ flat(B)
            @test flat(Bt / T) ≈ flat(Bt) / F
        end
        U = UpperTriangular(A)
        @test flat(U * U) ≈ flat(Matrix(U)) * flat(Matrix(U))
    end
end

@testset "eigmax, eigmin, and permute and scale in eigvals, eigvecs and eigen" begin
    A = [1.0 2 3; 0 -2 4; 0 0 5]
    for T in (UpperTriangular(A), LowerTriangular(copy(A')), UnitUpperTriangular(A), UnitLowerTriangular(copy(A')))
        @test eigmax(T) ≈ eigmax(Matrix(T))
        @test eigmin(T) ≈ eigmin(Matrix(T))
        @test eigvals(T; permute=false, scale=false) == eigvals(T)
        @test eigen(T; permute=false, scale=false).values == eigen(T).values
        @test eigvecs(T; permute=false, scale=false) == eigvecs(T)
    end
end

@static if COMPREHENSIVE
@testset "3-arg dot: zeros in y are not strong zeros (#1836)" begin
    n = 3
    @testset for TT in (UpperTriangular, UnitUpperTriangular, LowerTriangular, UnitLowerTriangular)
        for i in 1:n, j in 1:n
            A = ones(n, n); A[i, j] = Inf
            T = TT(A)
            # only test entries that are actually stored (and not implicitly unit)
            isinf(T[i, j]) || continue
            y = ones(n); y[j] = 0
            @test isnan(dot(ones(n), T, y))
        end
    end
end
end # COMPREHENSIVE

@testset "triangular corner cases" begin
    A = [1.0 2 3; 4 5 6; 7 8 10]
    Tri = Tridiagonal(ComplexF64[1+im, 2], ComplexF64[3, 4im, 5], ComplexF64[6, 7-im])
    @testset for TT in (UpperTriangular, UnitUpperTriangular, LowerTriangular, UnitLowerTriangular)
        T = TT(A)
        B = AbstractMatrix{Float64}(T)
        @test B == T && B isa TT
        @test parent(B) !== parent(T)
        # complex parent that is not strided
        @test real(TT(Tri)) == TT(real(Tri))
        @test parent(real(TT(Tri))) isa Tridiagonal
        @test dot(Float64[], TT(zeros(0, 0)), Float64[]) === 0.0
        # transpose(vector) / triangular of adjoint
        v = [1.0, 2, 3]
        @test transpose(v) / TT(A') ≈ transpose(v) / Matrix(TT(A'))
    end
    @testset for TT in (UpperTriangular, LowerTriangular)
        half = TT === UpperTriangular ? "lower" : "upper"
        @test_throws "cannot set indices in the $half triangular part" fill!(TT(zeros(2, 2)), 1)
        T = TT(A)
        # destination of a different shape: the elements, also the zeros, are copied in
        # linear order, and the rest is left alone
        D = copyto!(ones(4, 4), T)
        @test D == copyto!(ones(4, 4), Matrix(T))
        @test vec(D)[1:9] == vec(Matrix(T)) && all(isone, vec(D)[10:end])
        # scaling with a parent that is not strided
        T = TT(Tri)
        M = Matrix(T)
        for S in (T*2, 2*T, T/2, 2\T)
            @test S isa TT
        end
        @test T*2 == 2*T == M*2
        @test T/2 == 2\T == M/2
    end
    @test_throws ArgumentError eigvecs(UpperTriangular(big.(A)))
end

@static if COMPREHENSIVE
@testset "l/rdiv! with lazy adjoint/transpose parent" begin
    M = ComplexF64[1 2+3im 1im; 4-1im 5 2-im; 3+im 2im 7]
    B = ComplexF64[1 2 3; 4 5 6]
    # the last two parents are not BLAS compatible, and take the generic path
    for P in (transpose(M'), adjoint(transpose(M)), transpose(big.(M)), big.(M)')
        for W in (UpperTriangular, UnitUpperTriangular, LowerTriangular, UnitLowerTriangular)
            A = W(P)
            @test B / A ≈ B / Matrix(A)
            C = zeros(eltype(A), 3, 3)
            @test_throws DimensionMismatch ldiv!(C, A, ones(2, 2))
            @test_throws DimensionMismatch ldiv!(C, A, copy(transpose(B)))
            @test_throws DimensionMismatch LinearAlgebra._rdiv!(C, ones(2, 2), A)
            @test_throws DimensionMismatch LinearAlgebra._rdiv!(C, B, A)
        end
    end
end
end # COMPREHENSIVE

@testset "log and fractional power, few square roots" begin
    # 2x2 block of a real Schur form for which log takes a single square root
    A = [1.0 -0.5; 0.5 1.0]
    r, θ = hypot(1, 0.5), atan(0.5)
    @test log(A) ≈ [log(r) -θ; θ log(r)]
    # close to the identity, so powm needs no square roots; U = I + N with N^2 = 0
    for ε in (1e-6, 1e-3)
        U = UpperTriangular([1.0 ε; 0 1.0])
        @test U^0.3 ≈ UpperTriangular([1.0 0.3ε; 0 1.0])
    end
end

@testset "eigvecs and eigen don't overwrite the parent" begin
    for T in (Float64, ComplexF64), TT in (UpperTriangular, UnitUpperTriangular, LowerTriangular, UnitLowerTriangular)
        M = T[1 2 3; 4 5 6; 7 8 10]
        A = TT(copy(M))
        V = eigvecs(A)
        @test parent(A) == M
        F = eigen(A)
        @test parent(A) == M
        @test V ≈ F.vectors
        @test A * F.vectors ≈ F.vectors * Diagonal(F.values)
    end
end

@testset "log with banded parents and with NaN" begin
    # the logarithm fills the upper triangle, which a banded parent can't hold
    B = Bidiagonal([1.0, 100, 3], [5.0, 2], :U)
    for A in (UpperTriangular(B), UnitUpperTriangular(B), Tridiagonal([0.0, 0], [1.0, 100, 3], [5.0, 2]))
        @test log(A) ≈ log(Matrix(A))
    end
    # NaNs propagate into the result instead of throwing
    for T in (Float64, ComplexF64)
        L = log(UpperTriangular(T[1 2 3; 0 NaN 4; 0 0 5]))
        @test isnan(L[2,2]) && isnan(L[1,2]) && isnan(L[2,3])
        @test L[1,1] == 0 && L[3,3] ≈ log(5)
        L = log(UpperTriangular(T[1 NaN 3; 0 2 4; 0 0 5]))
        @test isnan(L[1,2]) && isnan(L[1,3])
        @test diag(L) ≈ log.([1, 2, 5])
    end
end

@testset "log reads no uninitialized memory" begin
    # log_quasitriu overwrites a copy of its argument, and the square roots in it read the parent
    # of that copy below the diagonal, which was left uninitialized; this gave NaNs or wrong
    # results at random
    A = UpperTriangular(Matrix(Bidiagonal(fill(1.5, 200), fill(0.1, 199), :U)))
    for _ in 1:3
        L = log(A)
        @test all(isfinite, L)
        @test exp(Matrix(L)) ≈ A
    end
    for A0 in (A, UnitUpperTriangular(A), UpperTriangular(Bidiagonal([1.0, 2], [3.0], :U)))
        @test iszero(tril(parent(LinearAlgebra._log_quasitriu_copy(Float64, A0)), -1))
    end
    # nor what is stored below the diagonal of the parent, which the wrapper hides
    for d in (1.5, -1.5)
        M = Matrix(Bidiagonal(fill(d, 200), fill(0.1, 199), :U))
        Mnan = copy(M)
        Mnan[CartesianIndices(M)[[i > j for i in 1:200, j in 1:200]]] .= NaN
        @test isequal(log(UpperTriangular(Mnan)), log(UpperTriangular(M)))
        @test isequal(log(UnitUpperTriangular(Mnan)), log(UnitUpperTriangular(M)))
    end
end

@testset "log of half-precision triangular matrices" begin
    for T in (Float16, ComplexF16), W in (UpperTriangular, UnitUpperTriangular)
        A = W(T[1 0.5 0.25; 0 2 0.5; 0 0 3])
        L = log(A)
        @test L isa UpperTriangular{T}
        @test L ≈ log(T <: Complex ? ComplexF64.(Matrix(A)) : Float64.(Matrix(A)))
    end
    # a negative eigenvalue gives a complex logarithm
    A = UpperTriangular(Float16[-1 0.5; 0 2])
    @test log(A) isa UpperTriangular{ComplexF16}
    @test log(A) ≈ log(Float64.(Matrix(A)))
end

@testset "integer powers of Bool unit triangular matrices (#1869)" begin
    for (T, B) in ((UnitUpperTriangular, Bool[1 1 1; 0 1 1; 0 0 1]),
                   (UnitLowerTriangular, Bool[1 0 0; 1 1 0; 1 1 1]))
        A = T(B)
        M = Matrix(A)
        for p in 0:4
            @test A^p == M^p
        end
        @test A^2 isa T{Int}
    end
end

@testset "cbrt of integer triangular matrices" begin
    for (T, A) in ((UpperTriangular, [2 1; 0 3]), (LowerTriangular, [2 0; 1 3]))
        C = cbrt(T(A))
        @test C isa T{Float64}
        @test C ≈ cbrt(float(A))
        @test C^3 ≈ A
    end
    E = cbrt(UpperTriangular([8 0; 0 27]))
    @test E isa UpperTriangular{Float64}
    @test E == [2 0; 0 3]
end

@testset "issue #1907: rmul! of two triangular matrices" begin
    @testset for T in (Int, Float64)
        a, b, c = T[9 2 3; 9 9 4; 9 9 9], T[7 -1 2; 7 7 5; 7 7 7], T[1 -1 2; 7 1 5; 7 7 1]
        at, bt, ct = (copy(transpose(x)) for x in (a, b, c))
        for (A, B) in ((UnitUpperTriangular(a), UnitUpperTriangular(b)),
                       (UnitUpperTriangular(a), UpperTriangular(c)),
                       (UnitUpperTriangular(a), transpose(UnitLowerTriangular(bt))),
                       (UnitLowerTriangular(at), UnitLowerTriangular(bt)),
                       (UnitLowerTriangular(at), LowerTriangular(ct)),
                       (UnitLowerTriangular(at), adjoint(UnitUpperTriangular(b))))
            MA, MB = Matrix(A), Matrix(B)
            @test rmul!(A, B)::typeof(A) == MA * MB
        end
        # the product is not lower triangular
        L = LowerTriangular(T[0 0 0; -2 2 0; 0 -2 0])
        @test_throws ArgumentError rmul!(L, UnitUpperTriangular(T[1 2 -1; 0 1 1; 0 0 1]))
    end
end

@testset "istriu/istril for empty triangular matrices" begin
    E = zeros(0, 0)
    for T in (UpperTriangular, UnitUpperTriangular, LowerTriangular, UnitLowerTriangular),
            k in -1:1, f in (istril, istriu)
        @test f(T(E), k) == f(E, k)
    end
end

end # module TestTriangular
