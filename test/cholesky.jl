# This file is a part of Julia. License is MIT: https://julialang.org/license

module TestCholesky

isdefined(Main, :pruned_old_LA) || @eval Main include("prune_old_LA.jl")

using Test, LinearAlgebra, Random
using LinearAlgebra: BlasComplex, BlasFloat, BlasReal, QRPivoted,
    PosDefException, RankDeficientException, chkfullrank

const TESTDIR = joinpath(dirname(pathof(LinearAlgebra)), "..", "test")
const TESTHELPERS = joinpath(TESTDIR, "testhelpers", "testhelpers.jl")
isdefined(Main, :LinearAlgebraTestHelpers) || Base.include(Main, TESTHELPERS)

using Main.LinearAlgebraTestHelpers.Quaternions
using Main.LinearAlgebraTestHelpers: COMPREHENSIVE

# parents of `Symmetric(A, uplo)` and `Hermitian(A, uplo)` for a Hermitian `A`, which hold the
# entries of `B` where the wrapper ignores them, so that reading them shows
symparent(A, B, uplo) = uplo == :U ? A + tril(B, -1) : A + triu(B, 1)
hermparent(A, B, uplo) = symparent(A, B, uplo) + Diagonal(diag(B) .- real.(diag(B)))

function unary_ops_tests(a, ca, tol; n=size(a, 1))
    @test inv(ca)*a ≈ Matrix(I, n, n)
    @test a*inv(ca) ≈ Matrix(I, n, n)
    @test abs((det(ca) - det(a))/det(ca)) <= tol # Ad hoc, but statistically verified, revisit
    @test logdet(ca) ≈ logdet(a) broken = eltype(a) <: Quaternion
    @test logdet(ca) ≈ log(det(ca)) # logdet is less likely to overflow
    logabsdet_ca = logabsdet(ca)
    logabsdet_a = logabsdet(a)
    @test logabsdet_ca[1] ≈ logabsdet_a[1]
    @test logabsdet_ca[2] ≈ logabsdet_a[2]
    @test isposdef(ca)
    @test_throws FieldError ca.Z
    @test size(ca) == size(a)
    @test Array(copy(ca)) ≈ a
    @test tr(ca) ≈ tr(a) skip=ca isa CholeskyPivoted
end

function factor_recreation_tests(a_U, a_L)
    c_U = cholesky(a_U)
    c_L = cholesky(a_L)
    cl  = c_L.U
    ls = c_L.L
    @test Array(c_U) ≈ Array(c_L) ≈ a_U
    @test ls*ls' ≈ a_U
    @test triu(c_U.factors) ≈ c_U.U
    @test tril(c_L.factors) ≈ c_L.L
    @test istriu(cl)
    @test cl'cl ≈ a_U
    @test cl'cl ≈ a_L
end

@testset "core functionality" begin
    n = 10

    # Split n into 2 parts for tests needing two matrices
    n1 = div(n, 2)
    n2 = 2*n1

    Random.seed!(12344)

    areal = randn(n,n)/2
    aimg  = randn(n,n)/2
    a2real = randn(n,n)/2
    a2img  = randn(n,n)/2
    breal = randn(n,2)/2
    bimg  = randn(n,2)/2

    for eltya in (Float64, ComplexF64, BigFloat, Complex{BigFloat}, Quaternion{Float64}, Int,
                  (@static COMPREHENSIVE ? (Float32, ComplexF32) : ())...)
        a = if eltya == Int
            rand(1:7, n, n)
        elseif eltya <: Real
            convert(Matrix{eltya}, areal)
        elseif eltya <: Complex
            convert(Matrix{eltya}, complex.(areal, aimg))
        else
            convert(Matrix{eltya}, Quaternion.(areal, aimg, a2real, a2img))
        end

        ε = εa = eps(abs(float(one(eltya))))

        # Test of symmetric pos. def. strided matrix
        apd  = Matrix(Hermitian(a'*a))
        capd  = @inferred cholesky(apd)
        r     = capd.U
        κ     = cond(apd, 1) #condition number

        unary_ops_tests(apd, capd, ε*κ*n)
        if eltya != Int
            @test Factorization{eltya}(capd) === capd
            if eltya <: Real
                @test Array(Factorization{complex(eltya)}(capd)) ≈ Array(cholesky(complex(apd)))
                @test eltype(Factorization{complex(eltya)}(capd)) == complex(eltya)
            end
        end
        @testset "throw for non-square input" begin
            A = rand(eltya, 2, 3)
            @test_throws DimensionMismatch cholesky(A)
            @test_throws DimensionMismatch cholesky!(A)
        end

        #Test error bound on reconstruction of matrix: LAWNS 14, Lemma 2.1

        #these tests were failing on 64-bit linux when inside the inner loop
        #for eltya = ComplexF32 and eltyb = Int. The E[i,j] had NaN32 elements
        #but only with Random.seed!(1234321) set before the loops.
        E = abs.(apd - r'*r)
        for i=1:n, j=1:n
            @test E[i,j] <= (n+1)ε/(1-(n+1)ε)*sqrt(real(apd[i,i]*apd[j,j]))
        end
        E = abs.(apd - Matrix(capd))
        for i=1:n, j=1:n
            @test E[i,j] <= (n+1)ε/(1-(n+1)ε)*sqrt(real(apd[i,i]*apd[j,j]))
        end
        @test LinearAlgebra.issuccess(capd)
        @inferred(logdet(capd))

        apos = real(apd[1,1])
        @test all(x -> x ≈ √apos, cholesky(apos).factors)

        # Test cholesky with Symmetric/Hermitian upper/lower
        apds  = Symmetric(symparent(apd, a, :U))
        apdsL = Symmetric(symparent(apd, a, :L), :L)
        apdh  = Hermitian(hermparent(apd, a, :U))
        apdhL = Hermitian(hermparent(apd, a, :L), :L)
        if eltya <: Real
            capds = cholesky(apds)
            unary_ops_tests(apds, capds, ε*κ*n)
            if eltya <: BlasReal
                capds = cholesky!(copy(apds))
                unary_ops_tests(apds, capds, ε*κ*n)
            end
            ulstring = sprint((t, s) -> show(t, "text/plain", s), capds.UL)
            @test sprint((t, s) -> show(t, "text/plain", s), capds) == "$(typeof(capds))\nU factor:\n$ulstring"
        else
            capdh = cholesky(apdh)
            unary_ops_tests(apdh, capdh, ε*κ*n)
            capdh = cholesky!(copy(apdh))
            unary_ops_tests(apdh, capdh, ε*κ*n)
            capdh = cholesky!(copy(apd))
            unary_ops_tests(apd, capdh, ε*κ*n)
            ulstring = sprint((t, s) -> show(t, "text/plain", s), capdh.UL)
            @test sprint((t, s) -> show(t, "text/plain", s), capdh) == "$(typeof(capdh))\nU factor:\n$ulstring"
        end

        # test cholesky of 2x2 Strang matrix
        S = SymTridiagonal{eltya}([2, 2], [-1])
        for uplo in (:U, :L)
            @test Matrix(@inferred cholesky(Hermitian(S, uplo))) ≈ S
            if eltya <: Real
                @test Matrix(@inferred cholesky(Symmetric(S, uplo))) ≈ S
            end
        end
        @test Matrix(cholesky(S).U) ≈ [2 -1; 0 float(eltya)(sqrt(real(eltya)(3)))] / float(eltya)(sqrt(real(eltya)(2)))
        @test Matrix(cholesky(S)) ≈ S

        # test extraction of factor and re-creating original matrix
        if eltya <: Real
            factor_recreation_tests(apds, apdsL)
        else
            factor_recreation_tests(apdh, apdhL)
        end

        #pivoted upper Cholesky
        for tol in (0.0, -1.0), APD in (apdh, apdhL)
            cpapd = cholesky(APD, RowMaximum(), tol=tol)
            unary_ops_tests(APD, cpapd, ε*κ*n)
            @test rank(cpapd) == n
            @test all(diff(real(diag(cpapd.factors))).<=0.) # diagonal should be non-increasing

            @test cpapd.P*cpapd.L*cpapd.U*cpapd.P' ≈ apd
        end

        for eltyb in (Float64, ComplexF64, Int, (@static COMPREHENSIVE ? (Float32, ComplexF32) : ())...)
            b = if eltya <: Quaternion
                convert(Matrix{eltya}, Quaternion.(breal, bimg, bimg, bimg))
            elseif eltyb == Int
                rand(1:5, n, 2)
            elseif eltyb <: Complex
                convert(Matrix{eltyb}, complex.(breal, bimg))
            elseif eltyb <: Real
                convert(Matrix{eltyb}, breal)
            end
            εb = eps(abs(float(one(eltyb))))
            ε = max(εa,εb)

            for b in (b, view(b, 1:n, 1)) # Array and SubArray

                # Test error bound on linear solver: LAWNS 14, Theorem 2.1
                # This is a surprisingly loose bound
                x = capd\b
                @test norm(x-apd\b,1)/norm(x,1) <= (3n^2 + n + n^3*ε)*ε/(1-(n+1)*ε)*κ
                @test norm(apd*x-b,1)/norm(b,1) <= (3n^2 + n + n^3*ε)*ε/(1-(n+1)*ε)*κ

                @test norm(a*(capd\(a'*b)) - b,1)/norm(b,1) <= ε*κ*n # Ad hoc, revisit

                lapd = cholesky(apdhL)
                @test norm(apd * (lapd\b) - b)/norm(b) <= ε*κ*n
                @test norm(apd * (lapd\b[1:n]) - b[1:n])/norm(b[1:n]) <= ε*κ*n

                cpapd = cholesky(apdh, RowMaximum())
                @test norm(apd * (cpapd\b) - b)/norm(b) <= ε*κ*n # Ad hoc, revisit
                @test norm(apd * (cpapd\b[1:n]) - b[1:n])/norm(b[1:n]) <= ε*κ*n

                lpapd = cholesky(apdhL, RowMaximum())
                @test norm(apd * (lpapd\b) - b)/norm(b) <= ε*κ*n # Ad hoc, revisit
                @test norm(apd * (lpapd\b[1:n]) - b[1:n])/norm(b[1:n]) <= ε*κ*n
            end
        end

        for eltyb in (Float64, ComplexF64)
            Breal = convert(Matrix{BigFloat}, randn(n,n)/2)
            Bimg  = convert(Matrix{BigFloat}, randn(n,n)/2)
            B = if eltya <: Quaternion
                Quaternion.(Float64.(Breal), Float64.(Bimg), Float64.(Bimg), Float64.(Bimg))
            elseif eltya <: Complex || eltyb <: Complex
                complex.(Breal, Bimg)
            else
                Breal
            end
            εb = eps(abs(float(one(eltyb))))
            ε = max(εa,εb)

            for B in (B, view(B, 1:n, 1:n)) # Array and SubArray

                # Test error bound on linear solver: LAWNS 14, Theorem 2.1
                # This is a surprisingly loose bound
                BB = copy(B)
                ldiv!(capd, BB)
                @test norm(apd \ B - BB, 1) / norm(BB, 1) <= (3n^2 + n + n^3*ε)*ε/(1-(n+1)*ε)*κ
                @test norm(apd * BB - B, 1) / norm(B, 1) <= (3n^2 + n + n^3*ε)*ε/(1-(n+1)*ε)*κ
                cpapd = cholesky(apdh, RowMaximum())
                BB = copy(B)
                ldiv!(cpapd, BB)
                @test norm(apd \ B - BB, 1) / norm(BB, 1) <= (3n^2 + n + n^3*ε)*ε/(1-(n+1)*ε)*κ
                @test norm(apd * BB - B, 1) / norm(B, 1) <= (3n^2 + n + n^3*ε)*ε/(1-(n+1)*ε)*κ
            end
        end

        @testset "solve with generic Cholesky" begin
            Breal = convert(Matrix{BigFloat}, randn(n,n)/2)
            Bimg  = convert(Matrix{BigFloat}, randn(n,n)/2)
            B = if eltya <: Quaternion
                eltya.(Breal, Bimg, Bimg, Bimg)
            elseif eltya <: Complex
                complex.(Breal, Bimg)
            else
                Breal
            end
            εb = eps(abs(float(one(eltype(B)))))
            ε = max(εa,εb)

            for B in (B, view(B, 1:n, 1:n)) # Array and SubArray

                # Test error bound on linear solver: LAWNS 14, Theorem 2.1
                # This is a surprisingly loose bound
                cpapd = cholesky(eltya <: Real ? apds : apdh)
                BB = copy(B)
                rdiv!(BB, cpapd)
                @test norm(B / apd - BB, 1) / norm(BB, 1) <= (3n^2 + n + n^3*ε)*ε/(1-(n+1)*ε)*κ
                @test norm(BB * apd - B, 1) / norm(B, 1) <= (3n^2 + n + n^3*ε)*ε/(1-(n+1)*ε)*κ
                cpapd = cholesky(eltya <: Real ? apdsL : apdhL)
                BB = copy(B)
                rdiv!(BB, cpapd)
                @test norm(B / apd - BB, 1) / norm(BB, 1) <= (3n^2 + n + n^3*ε)*ε/(1-(n+1)*ε)*κ
                @test norm(BB * apd - B, 1) / norm(B, 1) <= (3n^2 + n + n^3*ε)*ε/(1-(n+1)*ε)*κ
                cpapd = cholesky(eltya <: Real ? apds : apdh, RowMaximum())
                BB = copy(B)
                rdiv!(BB, cpapd)
                @test norm(B / apd - BB, 1) / norm(BB, 1) <= (3n^2 + n + n^3*ε)*ε/(1-(n+1)*ε)*κ
                @test norm(BB * apd - B, 1) / norm(B, 1) <= (3n^2 + n + n^3*ε)*ε/(1-(n+1)*ε)*κ
                cpapd = cholesky(eltya <: Real ? apdsL : apdhL, RowMaximum())
                BB = copy(B)
                rdiv!(BB, cpapd)
                @test norm(B / apd - BB, 1) / norm(BB, 1) <= (3n^2 + n + n^3*ε)*ε/(1-(n+1)*ε)*κ
                @test norm(BB * apd - B, 1) / norm(B, 1) <= (3n^2 + n + n^3*ε)*ε/(1-(n+1)*ε)*κ
            end
        end
        if eltya <: BlasFloat
            @testset "generic cholesky!" begin
                if eltya <: Complex
                    A = complex.(randn(5,5), randn(5,5))
                else
                    A = randn(5,5)
                end
                A = convert(Matrix{eltya}, A'A)
                R = randn(eltya, 5, 5)
                @test Matrix(cholesky(A).L) ≈ Matrix(invoke(LinearAlgebra._chol!, Tuple{AbstractMatrix, Type{LowerTriangular}}, hermparent(A, R, :L), LowerTriangular)[1])
                @test Matrix(cholesky(A).U) ≈ Matrix(invoke(LinearAlgebra._chol!, Tuple{AbstractMatrix, Type{UpperTriangular}}, hermparent(A, R, :U), UpperTriangular)[1])
            end
        end
    end

    @testset "eltype/matrixtype conversions" begin
        apd  = Matrix(Hermitian(areal'*areal))
        capd = cholesky(apd)
        @test convert(Cholesky{Float64}, capd) === capd
        @test convert(Cholesky{Float64,Matrix{Float64}}, capd) === convert(typeof(capd), capd) === capd
        @test eltype(convert(Cholesky{Float32}, capd)) === Float32
        @test eltype(convert(Cholesky{Float32,Matrix{Float32}}, capd)) === Float32

        capd = cholesky(apd, RowMaximum())
        @test convert(CholeskyPivoted{Float64}, capd) === capd
        @test convert(CholeskyPivoted{Float64,Matrix{Float64}}, capd) === capd
        @test convert(CholeskyPivoted{Float64,Matrix{Float64},Vector{Int}}, capd) === convert(typeof(capd), capd) === capd
        @test eltype(convert(CholeskyPivoted{Float32}, capd)) === Float32
        @test eltype(convert(CholeskyPivoted{Float32,Matrix{Float32}}, capd)) === Float32
        @test eltype(convert(CholeskyPivoted{Float32,Matrix{Float32},Vector{Int}}, capd)) === Float32
        @test eltype(convert(CholeskyPivoted{Float32,Matrix{Float32},Vector{Int16}}, capd).piv) === Int16
    end
end

@testset "behavior for non-positive definite matrices" for T in (Float64, ComplexF64, BigFloat)
    A = T[1 2; 2 1]
    B = T[1 2; 0 1]
    C = T[2 0; 0 0]
    HA = Hermitian(T[1 2; 7 1]) # == Hermitian(A)
    # check = (true|false)
    for M in (A, HA, B, C)
        @test_throws PosDefException cholesky(M)
        @test_throws PosDefException cholesky!(copy(M))
        @test_throws PosDefException cholesky(M; check = true)
        @test_throws PosDefException cholesky!(copy(M); check = true)
        @test !issuccess(cholesky(M; check = false))
        @test !issuccess(cholesky!(copy(M); check = false))
    end
    for M in (A, HA) # hermitian, but not semi-positive definite
        @test_throws RankDeficientException cholesky(M, RowMaximum())
        @test_throws RankDeficientException cholesky!(copy(M), RowMaximum())
        @test_throws RankDeficientException cholesky(M, RowMaximum(); check = true)
        @test_throws RankDeficientException cholesky!(copy(M), RowMaximum(); check = true)
        @test !issuccess(cholesky(M, RowMaximum(); check = false))
        @test !issuccess(cholesky!(copy(M), RowMaximum(); check = false))
        C = cholesky(M, RowMaximum(); check = false)
        @test_throws RankDeficientException chkfullrank(C)
        C = cholesky!(copy(M), RowMaximum(); check = false)
        @test_throws RankDeficientException chkfullrank(C)
    end
    for M in (B,) # not hermitian
        @test_throws PosDefException(-1) cholesky(M, RowMaximum())
        @test_throws PosDefException(-1) cholesky!(copy(M), RowMaximum())
        @test_throws PosDefException(-1) cholesky(M, RowMaximum(); check = true)
        @test_throws PosDefException(-1) cholesky!(copy(M), RowMaximum(); check = true)
        @test !issuccess(cholesky(M, RowMaximum(); check = false))
        @test !issuccess(cholesky!(copy(M), RowMaximum(); check = false))
        C = cholesky(M, RowMaximum(); check = false)
        @test_throws RankDeficientException chkfullrank(C)
        C = cholesky!(copy(M), RowMaximum(); check = false)
        @test_throws RankDeficientException chkfullrank(C)
    end
    @test !isposdef(A)
    str = sprint((io, x) -> show(io, "text/plain", x), cholesky(A; check = false))
end

@testset "Cholesky factor of Matrix with non-commutative elements, here 2x2-matrices" begin
    X = Matrix{Float64}[0.1*rand(2,2) for i in 1:3, j = 1:3]
    L = Matrix(LinearAlgebra._chol!(X*X', LowerTriangular)[1])
    U = Matrix(LinearAlgebra._chol!(X*X', UpperTriangular)[1])
    XX = Matrix(X*X')

    @test sum(sum(norm, L*L' - XX)) < eps()
    @test sum(sum(norm, U'*U - XX)) < eps()
end

@testset "Non-strided Cholesky solves" begin
    B = randn(5, 5)
    v = rand(5)
    @test cholesky(Diagonal(v)) \ B ≈ Diagonal(v) \ B
    @test B / cholesky(Diagonal(v)) ≈ B / Diagonal(v)
    @test inv(cholesky(Diagonal(v)))::Diagonal ≈ Diagonal(1 ./ v)
end

@testset "lmul! and rmul! with Cholesky" begin
    for T in (Float64, ComplexF64, BigFloat), uplo in (:U, :L)
        A = T <: Complex ? T[4 1+im 0; 1-im 5 2im; 0 -2im 6] : T[4 1 0; 1 5 2; 0 2 6]
        C = cholesky(Hermitian(A, uplo))
        B = T[1 2; 3 4; 5 6]
        b = T[1, 2, 3]
        @test lmul!(C, copy(B)) ≈ A * B
        @test lmul!(C, copy(b)) ≈ A * b
        @test rmul!(copy(B'), C) ≈ B' * A
        if T === Float64
            @test (@allocated lmul!(C, B)) == 0
            Bt = copy(B')
            @test (@allocated rmul!(Bt, C)) == 0
        end
    end
end

struct WrappedVector{T} <: AbstractVector{T}
    data::Vector{T}
end
Base.copy(v::WrappedVector) = WrappedVector(copy(v.data))
Base.size(v::WrappedVector) = size(v.data)
Base.getindex(v::WrappedVector, i::Integer) = getindex(v.data, i)
Base.setindex!(v::WrappedVector, val, i::Integer) = setindex!(v.data, val, i)

@testset "cholesky up- and downdates" begin
    A = complex.(randn(10,5), randn(10, 5))
    v = complex.(randn(5), randn(5))
    w = WrappedVector(v)
    R = complex.(randn(5, 5), randn(5, 5))
    for uplo in (:U, :L)
        AcA = A'*A
        BcB = AcA + v*v'
        BcB = (BcB + BcB')/2
        F = cholesky(Hermitian(hermparent(AcA, R, uplo), uplo))
        G = cholesky(Hermitian(hermparent(BcB, R, uplo), uplo))
        @test getproperty(lowrankupdate(F, v), uplo) ≈ getproperty(G, uplo)
        @test getproperty(lowrankupdate(F, w), uplo) ≈ getproperty(G, uplo)
        @test_throws DimensionMismatch lowrankupdate(F, Vector{eltype(v)}(undef,length(v)+1))
        @test getproperty(lowrankdowndate(G, v), uplo) ≈ getproperty(F, uplo)
        @test getproperty(lowrankdowndate(G, w), uplo) ≈ getproperty(F, uplo)
        @test_throws DimensionMismatch lowrankdowndate(G, Vector{eltype(v)}(undef,length(v)+1))
    end
end

@testset "cholesky up- and downdates with a matrix" begin
    A = complex.(randn(10,5), randn(10, 5))
    V = complex.(randn(5, 3), randn(5, 3))
    R = complex.(randn(5, 5), randn(5, 5))
    for uplo in (:U, :L)
        AcA = Hermitian(hermparent(A'*A, R, uplo), uplo)
        BcB = hermitianpart!(AcA + V*V', uplo)
        F = cholesky(AcA)
        G = cholesky(BcB)
        # The stored factor; the other triangle of `factors` is undefined
        factor(C) = getproperty(C, uplo)
        @test factor(lowrankupdate(F, V)) ≈ factor(G)
        @test factor(lowrankdowndate(G, V)) ≈ factor(F)
        # The same as updating with one column after the other
        @test factor(lowrankupdate(F, V)) == factor(foldl(lowrankupdate, eachcol(V); init=F))
        @test factor(lowrankdowndate(G, V)) == factor(foldl(lowrankdowndate, eachcol(V); init=G))
        # A single column is a vector
        @test factor(lowrankupdate(F, V[:, 1:1])) == factor(lowrankupdate(F, V[:, 1]))
        @test factor(lowrankdowndate(G, V[:, 1:1])) == factor(lowrankdowndate(G, V[:, 1]))
        # In place, with `V` destroyed
        C, W = copy(F), copy(V)
        @test lowrankupdate!(C, W) === C
        @test factor(C) ≈ factor(G)
        @test lowrankdowndate!(C, W .= V) === C
        @test factor(C) ≈ factor(F)
        @test factor(lowrankupdate(F, similar(V, 5, 0))) == factor(F)
        @test_throws DimensionMismatch lowrankupdate(F, similar(V, 6, 3))
        @test_throws DimensionMismatch lowrankdowndate(G, similar(V, 6, 3))
        @test_throws PosDefException lowrankdowndate(F, 10 .* V)
    end
end

@testset "issue #13243, unexpected nans in complex cholesky" begin
    apd = [5.8525753f0 + 0.0f0im -0.79540455f0 + 0.7066077f0im 0.98274714f0 + 1.3824869f0im 2.619998f0 + 1.8532984f0im -1.8306153f0 - 1.2336911f0im 0.32275113f0 + 0.015575029f0im 2.1968813f0 + 1.0640624f0im 0.27894387f0 + 0.97911835f0im 3.0476584f0 + 0.18548489f0im 0.3842994f0 + 0.7050991f0im
        -0.79540455f0 - 0.7066077f0im 8.313246f0 + 0.0f0im -1.8076122f0 - 0.8882447f0im 0.47806996f0 + 0.48494184f0im 0.5096429f0 - 0.5395974f0im -0.7285097f0 - 0.10360408f0im -1.1760061f0 - 2.7146957f0im -0.4271084f0 + 0.042899966f0im -1.7228563f0 + 2.8335886f0im 1.8942566f0 + 0.6389735f0im
        0.98274714f0 - 1.3824869f0im -1.8076122f0 + 0.8882447f0im 9.367975f0 + 0.0f0im -0.1838578f0 + 0.6468568f0im -1.8338387f0 + 0.7064959f0im 0.041852742f0 - 0.6556877f0im 2.5673025f0 + 1.9732997f0im -1.1148382f0 - 0.15693812f0im 2.4704504f0 - 1.0389464f0im 1.0858271f0 - 1.298006f0im
        2.619998f0 - 1.8532984f0im 0.47806996f0 - 0.48494184f0im -0.1838578f0 - 0.6468568f0im 3.1117508f0 + 0.0f0im -1.956626f0 + 0.22825956f0im 0.07081801f0 - 0.31801307f0im 0.3698375f0 - 0.5400855f0im 0.80686307f0 + 1.5315914f0im 1.5649154f0 - 1.6229297f0im -0.112077385f0 + 1.2014246f0im
        -1.8306153f0 + 1.2336911f0im 0.5096429f0 + 0.5395974f0im -1.8338387f0 - 0.7064959f0im -1.956626f0 - 0.22825956f0im 3.6439795f0 + 0.0f0im -0.2594722f0 + 0.48786148f0im -0.47636223f0 - 0.27821827f0im -0.61608654f0 - 2.01858f0im -2.7767487f0 + 1.7693765f0im 0.048102796f0 - 0.9741874f0im
        0.32275113f0 - 0.015575029f0im -0.7285097f0 + 0.10360408f0im 0.041852742f0 + 0.6556877f0im 0.07081801f0 + 0.31801307f0im -0.2594722f0 - 0.48786148f0im 3.624376f0 + 0.0f0im -1.6697118f0 + 0.4017511f0im -1.4397877f0 - 0.7550918f0im -0.31456697f0 - 1.0403451f0im -0.31978557f0 + 0.13701046f0im
        2.1968813f0 - 1.0640624f0im -1.1760061f0 + 2.7146957f0im 2.5673025f0 - 1.9732997f0im 0.3698375f0 + 0.5400855f0im -0.47636223f0 + 0.27821827f0im -1.6697118f0 - 0.4017511f0im 6.8273163f0 + 0.0f0im -0.10051322f0 + 0.24303961f0im 1.4415971f0 + 0.29750675f0im 1.221786f0 - 0.85654986f0im
        0.27894387f0 - 0.97911835f0im -0.4271084f0 - 0.042899966f0im -1.1148382f0 + 0.15693812f0im 0.80686307f0 - 1.5315914f0im -0.61608654f0 + 2.01858f0im -1.4397877f0 + 0.7550918f0im -0.10051322f0 - 0.24303961f0im 3.4057708f0 + 0.0f0im -0.5856801f0 - 1.0203559f0im 0.7103452f0 + 0.8422135f0im
        3.0476584f0 - 0.18548489f0im -1.7228563f0 - 2.8335886f0im 2.4704504f0 + 1.0389464f0im 1.5649154f0 + 1.6229297f0im -2.7767487f0 - 1.7693765f0im -0.31456697f0 + 1.0403451f0im 1.4415971f0 - 0.29750675f0im -0.5856801f0 + 1.0203559f0im 7.005772f0 + 0.0f0im -0.9617417f0 - 1.2486815f0im
        0.3842994f0 - 0.7050991f0im 1.8942566f0 - 0.6389735f0im 1.0858271f0 + 1.298006f0im -0.112077385f0 - 1.2014246f0im 0.048102796f0 + 0.9741874f0im -0.31978557f0 - 0.13701046f0im 1.221786f0 + 0.85654986f0im 0.7103452f0 - 0.8422135f0im -0.9617417f0 + 1.2486815f0im 3.4629636f0 + 0.0f0im]
    b = [-0.905011814118756 + 0.2847570854574069im -0.7122162951294634 - 0.630289556702497im
        -0.7620356655676837 + 0.15533508334193666im 0.39947219167701153 - 0.4576746001199889im
        -0.21782716937787788 - 0.9222220085490986im -0.727775859267237 + 0.50638268521728im
        -1.0509472322215125 + 0.5022165705328413im -0.7264975746431271 + 0.31670415674097235im
        -0.6650468984506477 - 0.5000967284800251im -0.023682508769195098 + 0.18093440285319276im
        -0.20604111555491242 + 0.10570814584017311im 0.562377322638969 - 0.2578030745663871im
        -0.3451346708401685 + 1.076948486041297im 0.9870834574024372 - 0.2825689605519449im
        0.25336108035924787 + 0.975317836492159im 0.0628393808469436 - 0.1253397353973715im
        0.11192755545114 - 0.1603741874112385im 0.8439562576196216 + 1.0850814110398734im
        -1.0568488936791578 - 0.06025820467086475im 0.12696236014017806 - 0.09853584666755086im]
    cholesky(Hermitian(apd, :L), RowMaximum()) \ b
    r = cholesky(apd).U
    E = abs.(apd - r'*r)
    ε = eps(abs(float(one(ComplexF32))))
    n = 10
    for i=1:n, j=1:n
        @test E[i,j] <= (n+1)ε/(1-(n+1)ε)*real(sqrt(apd[i,i]*apd[j,j]))
    end
end

@testset "cholesky Diagonal" begin
    # real
    d = abs.(randn(3)) .+ 0.1
    D = Diagonal(d)
    CD = cholesky(D)
    CM = cholesky(Matrix(D))
    @test CD isa Cholesky{Float64}
    @test CD.U ≈ Diagonal(.√d) ≈ CM.U
    @test D ≈ CD.L * CD.U
    @test CD.info == 0
    CD = cholesky(D, RowMaximum())
    CM = cholesky(Matrix(D), RowMaximum())
    @test CD isa CholeskyPivoted{Float64}
    @test CD.U ≈ Diagonal(.√sort(d, rev=true)) ≈ CM.U
    @test D ≈ Matrix(CD)
    @test CD.info == 0

    F = cholesky(Hermitian(I(3)))
    @test F isa Cholesky{Float64,<:Diagonal}
    @test Matrix(F) ≈ I(3)
    F = cholesky(I(3), RowMaximum())
    @test F isa CholeskyPivoted{Float64,<:Diagonal}
    @test Matrix(F) ≈ I(3)

    # real, failing
    @test_throws PosDefException cholesky(Diagonal([1.0, -2.0]))
    @test_throws RankDeficientException cholesky(Diagonal([1.0, -2.0]), RowMaximum())
    Dnpd = cholesky(Diagonal([1.0, -2.0]); check = false)
    @test Dnpd.info == 2
    Dnpd = cholesky(Diagonal([1.0, -2.0]), RowMaximum(); check = false)
    @test Dnpd.info == 1
    @test Dnpd.rank == 1

    # complex
    D = complex(D)
    CD = cholesky(Hermitian(D))
    CM = cholesky(Matrix(Hermitian(D)))
    @test CD isa Cholesky{ComplexF64,<:Diagonal}
    @test CD.U ≈ Diagonal(.√d) ≈ CM.U
    @test D ≈ CD.L * CD.U
    @test CD.info == 0
    CD = cholesky(D, RowMaximum())
    CM = cholesky(Matrix(D), RowMaximum())
    @test CD isa CholeskyPivoted{ComplexF64,<:Diagonal}
    @test CD.U ≈ Diagonal(.√sort(d, by=real, rev=true)) ≈ CM.U
    @test D ≈ Matrix(CD)
    @test CD.info == 0

    # complex, failing
    D[2, 2] = 0.0 + 0im
    @test_throws PosDefException cholesky(D)
    @test_throws RankDeficientException cholesky(D, RowMaximum())
    Dnpd = cholesky(D; check = false)
    @test Dnpd.info == 2
    Dnpd = cholesky(D, RowMaximum(); check = false)
    @test Dnpd.info == 1
    @test Dnpd.rank == 2

    # InexactError for Int
    @test_throws InexactError cholesky!(Diagonal([2, 1]))

    # tolerance
    D = Diagonal([0.5, 1])
    @test_throws RankDeficientException cholesky(D, RowMaximum(), tol=nextfloat(0.5))
    CD = cholesky(D, RowMaximum(), tol=nextfloat(0.5), check=false)
    @test rank(CD) == 1
    @test !issuccess(CD)
    @test Matrix(cholesky(D, RowMaximum(), tol=prevfloat(0.5))) ≈ D
end

@testset "Cholesky for AbstractMatrix" begin
    for T in (identity, big), M in (SymTridiagonal(fill(T(2.0), 4), ones(3)),
        Symmetric(SymTridiagonal(fill(T(2.0), 4), ones(3)), :U),
        Symmetric(SymTridiagonal(fill(T(2.0), 4), ones(3)), :L),
        Tridiagonal(ones(3), fill(T(2.0), 4), ones(3)),
        Hermitian(Tridiagonal(fill(-7.0, 3), fill(T(2.0), 4), ones(3)), :U),
        Hermitian(Bidiagonal(fill(T(2.0), 4), ones(3), :U), :U),
        Hermitian(Bidiagonal(fill(T(2.0), 4), ones(3), :U), :L),
        Hermitian(Bidiagonal(fill(T(2.0), 4), ones(3), :L), :L),
        )
        C = cholesky(M)
        @test C.L * C.U ≈ M
        @test parent(C.U) isa Bidiagonal
        M[1,1] *= -1
        @test_throws PosDefException cholesky(M)
        C = cholesky(M, check=false)
        @test C.info > 0
        M[1,1] *= -1
        M[end,end] *= -1
        @test_throws PosDefException cholesky(M)
        C = cholesky(M, check=false)
        @test C.info > 0
    end
    # test LowerTriangular version
    M = Hermitian(Bidiagonal(fill(2.0, 4), im * ones(3), :L), :L)
    C = cholesky!(copy(M))
    @test C.L * C.U ≈ M
    # non-(RealOrComplex) eltype
    B = Bidiagonal(randn(Quaternion{Float64}, 4), randn(Quaternion{Float64}, 3), :U)
    A = Tridiagonal(Hermitian(B'B))
    C = cholesky(A)
    @test C.L * C.U ≈ A
    @test parent(C.U) isa Bidiagonal
    q = randn(Quaternion{Float64}, 4)
    C = cholesky(Hermitian(Tridiagonal(A.dl, A.d + q .- real.(q), randn(Quaternion{Float64}, 3)), :L))
    @test C.L * C.U ≈ A
    @test parent(C.U) isa Bidiagonal
end

@testset "constructor with non-BlasInt arguments" begin

    x = rand(5,5)
    chol = cholesky(x'x)

    factors, uplo, info = chol.factors, chol.uplo, chol.info

    @test Cholesky(factors, uplo, Int32(info)) == chol
    @test Cholesky(factors, uplo, Int64(info)) == chol

    cholp = cholesky(x'x, RowMaximum())

    factors, uplo, piv, rank, tol, info =
        cholp.factors, cholp.uplo, cholp.piv, cholp.rank, cholp.tol, cholp.info

    @test CholeskyPivoted(factors, uplo, piv, Int32(rank), tol, info) == cholp
    @test CholeskyPivoted(factors, uplo, piv, Int64(rank), tol, info) == cholp

    @test CholeskyPivoted(factors, uplo, piv, rank, tol, Int32(info)) == cholp
    @test CholeskyPivoted(factors, uplo, piv, rank, tol, Int64(info)) == cholp

end

@testset "issue #33704, casting low-rank CholeskyPivoted to Matrix" begin
    A = randn(1,8)
    B = A'A
    C = cholesky(B, RowMaximum(), check=false)
    @test B ≈ Matrix(C)
end

@testset "CholeskyPivoted and Factorization" begin
    A = randn(8,8)
    B = A'A
    C = cholesky(B, RowMaximum(), check=false)
    @test CholeskyPivoted{eltype(C)}(C) === C
    @test Factorization{eltype(C)}(C) === C
    @test Array(CholeskyPivoted{complex(eltype(C))}(C)) ≈ Array(cholesky(complex(B), RowMaximum(), check=false))
    @test Array(Factorization{complex(eltype(C))}(C)) ≈ Array(cholesky(complex(B), RowMaximum(), check=false))
    @test eltype(Factorization{complex(eltype(C))}(C)) == complex(eltype(C))
end

@testset "REPL printing of CholeskyPivoted" begin
    A = randn(8,8)
    B = A'A
    C = cholesky(B, RowMaximum(), check=false)
    cholstring = sprint((t, s) -> show(t, "text/plain", s), C)
    rankstring = "$(C.uplo) factor with rank $(rank(C)):"
    factorstring = sprint((t, s) -> show(t, "text/plain", s), C.uplo == 'U' ? C.U : C.L)
    permstring   = sprint((t, s) -> show(t, "text/plain", s), C.p)
    @test cholstring == "$(summary(C))\n$rankstring\n$factorstring\npermutation:\n$permstring"
end

@testset "destructuring for Cholesky[Pivoted]" begin
    for val in (NoPivot(), RowMaximum())
        A = rand(8, 8)
        B = A'A
        C = cholesky(B, val, check=false)
        l, u = C
        @test l == C.L
        @test u == C.U
    end
end

@testset "issue #37356, diagonal elements of hermitian generic matrix" begin
    B = Hermitian(hcat([one(BigFloat) + im]))
    @test Matrix(cholesky(B)) ≈ B
    C = Hermitian(hcat([one(BigFloat) + im]), :L)
    @test Matrix(cholesky(C)) ≈ C
end

@testset "inverse of a generic Cholesky factorization is Hermitian" begin
    A = Complex{BigFloat}[4 1+im 0; 1-im 3 2im; 0 -2im 5]
    for uplo in (:U, :L), pivot in (NoPivot(), RowMaximum())
        @test ishermitian(inv(cholesky(Hermitian(A, uplo), pivot)))
    end
end

@testset "non-real diagonal of the parent of a quaternion Hermitian matrix" begin
    Q(s, i = 0.0, j = 0.0, k = 0.0) = Quaternion(s, i, j, k)
    b = Q(2.0, 0.0, 1.0)
    M = [Q(4.0, 3.0) b; b' Q(6.0, 0.0, 0.0, 1.0)]
    for uplo in (:U, :L)
        U = cholesky(Hermitian(M, uplo)).U
        @test U'U ≈ [Q(4.0) b; b' Q(6.0)]
    end
end

@testset "constructing a Cholesky factor from a triangular matrix" begin
    A = [1.0 2.0; 3.0 4.0]
    let
        U = UpperTriangular(A)
        C = Cholesky(U)
        @test C isa Cholesky{Float64}
        @test C.U == U
        @test C.L == U'
    end
    let
        L = LowerTriangular(A)
        C = Cholesky(L)
        @test C isa Cholesky{Float64}
        @test C.L == L
        @test C.U == L'
    end
end

@testset "adjoint of Cholesky" begin
    A = randn(5, 5)
    A = A'A
    F = cholesky(A)
    b = ones(size(A, 1))
    @test F\b == F'\b
end

@testset "Float16" begin
    A = Float16[4. 12. -16.; 12. 37. -43.; -16. -43. 98.]
    B = cholesky(A)
    B32 = cholesky(Float32.(A))
    @test B isa Cholesky{Float16, Matrix{Float16}}
    @test B.U isa UpperTriangular{Float16, <:AbstractMatrix{Float16}}
    @test B.L isa LowerTriangular{Float16, <:AbstractMatrix{Float16}}
    @test B.UL isa UpperTriangular{Float16, <:AbstractMatrix{Float16}}
    @test B.U ≈ B32.U
    @test B.L ≈ B32.L
    @test B.UL ≈ B32.UL
    @test Matrix(B) ≈ A
    B = cholesky(A, RowMaximum())
    B32 = cholesky(Float32.(A), RowMaximum())
    @test B isa CholeskyPivoted{Float16, <:AbstractMatrix{Float16}}
    @test B.U isa UpperTriangular{Float16, <:AbstractMatrix{Float16}}
    @test B.L isa LowerTriangular{Float16, <:AbstractMatrix{Float16}}
    @test B.U ≈ B32.U
    @test B.L ≈ B32.L
    @test Matrix(B) ≈ A
end

@testset "det and logdet" begin
    A = [4083 3825 5876 2048 4470 5490;
         3825 3575 5520 1920 4200 5140;
         5876 5520 8427 2940 6410 7903;
         2048 1920 2940 1008 2240 2740;
         4470 4200 6410 2240 4875 6015;
         5490 5140 7903 2740 6015 7370]
    B = cholesky(A, RowMaximum(), check=false)
    @test det(B)  ==  0.0
    @test det(B)  ≈  det(A) atol=eps()
    @test logdet(B)  ==  -Inf
    @test logabsdet(B)[1] == -Inf
end

@testset "partly initialized factors" begin
    @testset for uplo in ('U', 'L')
        M = Matrix{BigFloat}(undef, 2, 2)
        M[1,1] = M[2,2] = M[1+(uplo=='L'), 1+(uplo=='U')] = 3
        C = Cholesky(M, uplo, 0)
        @test C == C
        @test C.L == C.U'
        # parameters are arbitrary
        C = CholeskyPivoted(M, uplo, [1,2], 2, 0.0, 0)
        @test C.L == C.U'
    end
end

@testset "diag" begin
    for T in (Float64, ComplexF64), k in (0, 1, -3), uplo in (:U, :L)
        A = randn(T, 100, 100)
        C = cholesky(Hermitian(hermparent(A' * A, A, uplo), uplo))
        @test diag(A' * A, k) ≈ diag(C, k)
    end
end

@testset "cholesky_of_cholesky" begin
    for T in (Float64, ComplexF64), uplo in (:U, :L)
        A = randn(T, 100, 100)
        C = cholesky(Hermitian(hermparent(A' * A, A, uplo), uplo))
        CC = cholesky(C)
        @test C == CC
    end
end

@testset "accessing both L and U factors should avoid allocations" begin
    n = 30
    A = rand(n, n)
    Apd = A'A
    allowed_cost_of_overhead = 32
    @assert sizeof(Apd) > 4allowed_cost_of_overhead  # ensure that we could positively identify extra copies

    for uplo in (:L, :U)
        C = Symmetric(Apd, uplo)
        for val in (NoPivot(), RowMaximum())
            B = cholesky(C, val)
            B.L, B.U  # access once to ensure the accessor is compiled already
            @test (@allocated B.L) <= allowed_cost_of_overhead
            @test (@allocated B.U) <= allowed_cost_of_overhead
        end
    end
end

@testset "abstract eltypes are promoted according to the stored values (#287)" begin
    A = Real[4 2; 2 big(3)]
    C = cholesky(A)
    @test C isa Cholesky{BigFloat}
    @test C.U ≈ cholesky(BigFloat[4 2; 2 3]).U
    @test cholesky(Real[4 2; 2 3f0]) isa Cholesky{Float32}
    @test cholesky(Number[2 im; -im 2]).U ≈ cholesky(ComplexF64[2 im; -im 2]).U
end

@testset "generic Cholesky of an indefinite matrix, lower" begin
    A = Hermitian(big.([3.0 5; 2 0]), :L)
    C = cholesky(A; check = false)
    @test !issuccess(C)
    @test C.info == 2
    @test_throws PosDefException cholesky(A)
end

@testset "CholeskyPivoted of empty matrix" begin
    for T in (Float64, ComplexF64, BigFloat), uplo in (:U, :L), pivot in (NoPivot(), RowMaximum())
        A = Hermitian(zeros(T, 0, 0), uplo)
        F = cholesky(A, pivot)
        @test issuccess(F)
        pivot == RowMaximum() && @test rank(F) == 0
        @test F \ T[] == T[]
        @test_throws DimensionMismatch F \ ones(T, 1, 0)
        @test T[;;] / F == T[;;]
        @test_throws DimensionMismatch ones(T, 0, 1) / F
        uplo == :U ? (@test F.U'F.U == A) : (@test F.L*F.L' == A)
    end
end

@testset "pivoted cholesky of generic matrices with NaN pivots" begin
    for uplo in (:U, :L)
        # a NaN on the diagonal, and one off the diagonal only, which gives a NaN pivot later
        for M in (BigFloat[4 1 0; 1 NaN 2; 0 2 9], BigFloat[4 1 0; 1 5 NaN; 0 NaN 9])
            A = Hermitian(M, uplo)
            F = cholesky(A, RowMaximum(); check=false)
            @test !isposdef(F) && F.rank < 3
            @test_throws RankDeficientException cholesky(A, RowMaximum())
        end
    end
end

@testset "issue #1922: NaN pivots" begin
    for T in (Float64, ComplexF64), uplo in (:U, :L)
        # a NaN on the diagonal, and one off the diagonal only, with the first NaN pivot
        for (M, k) in ((T[4 1 0; 1 NaN 2; 0 2 9], 2), (T[4 1 0; 1 5 NaN; 0 NaN 9], 3))
            A = Hermitian(M, uplo)
            Ab = big.(A)
            @test !isposdef(A) && !isposdef(Ab)
            @test cholesky(A; check=false).info == cholesky(Ab; check=false).info == k
            @test_throws PosDefException cholesky(A)
        end
    end
end

@testset "nullspace(::CholeskyPivoted)" begin
    @testset for elty in (Float32, Float64, ComplexF32, ComplexF64, BigFloat)
        ε = eps(real(elty))
        # BigFloat has no SVD: compare with the result in Float64
        eltys = elty <: BigFloat ? Float64 : elty
        εs = eps(real(eltys))
        for (n, k) in ((10, 4), (10, 9), (12, 12), (40, 20))
            X = convert(Matrix{elty}, elty <: Complex ? randn(ComplexF64, n, k) : randn(n, k))
            # keep the full-rank case well-conditioned also in single precision
            A = k == n ? X * X' + n * I : X * X'
            As = convert(Matrix{eltys}, A)
            Ns = nullspace(As)
            s = svdvals(As)
            κ = s[1] / s[k]
            for uplo in (:U, :L), tol in (0.0, -1.0)
                F = cholesky(Hermitian(A, uplo), RowMaximum(); tol, check = false)
                N = @inferred nullspace(F)
                @test N isa Matrix{elty}
                # the default rtol finds the rank also when the factorization overestimates it
                @test size(N) == (n, n - k)
                @test norm(A * N, Inf) ≤ 100 * n * ε * opnorm(A, Inf)
                @test N' * N ≈ I atol = 100 * ε
                # same subspace as the SVD-based result: compare orthogonal projectors,
                # whose perturbation scales with the condition of the nonzero part of A
                @test norm(N * N' - Ns * Ns', Inf) ≤ 100 * n * εs * κ
            end
        end
        N = nullspace(cholesky(zeros(elty, 3, 3), RowMaximum(); check = false))
        @test N isa Matrix{elty}
        @test N * N' == I
        # the generic pivoted Cholesky does not support empty matrices; check = false since
        # LAPACK.pstrf! leaves the rank of an empty matrix undefined
        elty <: BigFloat || @test size(nullspace(cholesky(zeros(elty, 0, 0), RowMaximum(); check = false))) == (0, 0)
    end
    # tolerances apply to the pivots abs2(U[i,i]), and the rank is at most F.rank
    F = cholesky([1.0 0.0; 0.0 0.81], RowMaximum())
    @test size(nullspace(F), 2) == 0
    @test size(nullspace(F; rtol = 0.9), 2) == 1
    @test size(nullspace(F; atol = 0.9), 2) == 1
    @test abs.(nullspace(F; atol = 0.9)) ≈ [0.0; 1.0;;]
    @test size(nullspace(F; atol = 1.1), 2) == 2
    @test size(nullspace(cholesky([1.0 0.0; 0.0 0.81], RowMaximum(); tol = 0.9, check = false)), 2) == 1
    # a failed factorization of a non-Hermitian matrix
    @test_throws PosDefException nullspace(cholesky([1.0 2.0; 0.0 1.0], RowMaximum(); check = false))
    for T in (Float64, ComplexF64, BigFloat), uplo in (:U, :L)
        # a NaN leaves the nullspace undefined, also where the factorization stops before it
        @test_throws ArgumentError nullspace(cholesky(Hermitian(T[1 0 0; 0 1 0; 0 0 NaN], uplo), RowMaximum(); check = false))
        # an infinite pivot is nonzero, and every finite one is negligible next to it
        F = cholesky(Hermitian(T[Inf 1 0; 1 1 0; 0 0 1], uplo), RowMaximum(); check = false)
        @test abs.(nullspace(F)) == [0 0; 1 0; 0 1]
        # only the absolute tolerance applies
        @test size(nullspace(F; atol = 0.5)) == (3, 0)
    end
end

end # module TestCholesky
