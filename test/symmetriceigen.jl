# This file is a part of Julia. License is MIT: https://julialang.org/license

module TestSymmetricEigen

isdefined(Main, :pruned_old_LA) || @eval Main include("prune_old_LA.jl")

using Test, LinearAlgebra
using LinearAlgebra: DivideAndConquer, QRIteration, RobustRepresentations

# parents of `Symmetric(A, uplo)` and `Hermitian(A, uplo)` for a symmetric or Hermitian `A`,
# which hold the entries of `B` where the wrapper ignores them, so that reading them shows
symparent(A, B, uplo) = uplo == :U ? A + tril(B, -1) : A + triu(B, 1)
hermparent(A, B, uplo) = symparent(A, B, uplo) + Diagonal(diag(B) .- real.(diag(B)))

@testset "chol-eigen-eigvals" begin
    ## Cholesky decomposition based

    # eigenvalue sorting
    sf = x->(imag(x),real(x))

    ## Real valued
    A = Float64[1 1 0 0; 1 2 1 0; 0 1 3 1; 0 0 1 4]
    H = (A+A')/2
    B = Float64[2 1 4 3; 0 3 1 3; 3 1 0 0; 0 1 3 1]
    BH = (B+B')/2
    # PD matrix
    BPD = B*B'
    # eigen
    C = cholesky(BPD)
    e,v = eigen(A, C; sortby=sf)
    @test A*v ≈ BPD*v*Diagonal(e)
    # eigvals
    @test eigvals(A, BPD; sortby=sf) ≈ eigvals(A, C; sortby=sf)

    ## Complex valued
    A =  [1.0+im 1.0+1.0im 0 0; 1.0+1.0im 2.0+3.0im 1.0+1.0im 0; 0 1.0+2.0im 3.0+4.0im 1.0+5.0im; 0 0 1.0+1.0im 4.0+4.0im]
    AH = (A+A')/2
    B =  [2.0+2.0im 1.0+1.0im 4.0+4.0im 3.0+3.0im; 0 3.0+2.0im 1.0+1.0im 3.0+4.0im; 3.0+3.0im 1.0+4.0im 0 0; 0 1.0+2.0im 3.0+1.0im 1.0+1.0im]
    BH = (B+B')/2
    # PD matrix
    BPD = B*B'
    # eigen
    C = cholesky(BPD)
    e,v = eigen(A, C; sortby=sf)
    @test A*v ≈ BPD*v*Diagonal(e)
    # eigvals
    @test eigvals(A, BPD; sortby=sf) ≈ eigvals(A, C; sortby=sf)
end

@testset "Cholesky-based generalized eigenproblem with a non-real stored diagonal" begin
    B = ComplexF64[2 1; 1 2]
    for (uplo, M) in ((:U, ComplexF64[2+3im 1+im; 0 3]), (:L, ComplexF64[2+3im 0; 1-im 3]))
        # Hermitian(M, uplo) == [2 1+im; 1-im 3], and det(A - λB) = 3λ² - 8λ + 4
        H = Hermitian(M, uplo)
        @test eigvals(H, cholesky(B)) ≈ [2/3, 2]
        @test eigen(H, cholesky(B)).values ≈ [2/3, 2]
    end
end

@testset "issue #49533" begin
    # eigenvalue sorting
    sf = x->(imag(x),real(x))

    ## Real valued
    A = Float64[1 1 0 0; 1 2 1 0; 0 1 3 1; 0 0 1 4]
    B = Matrix(Diagonal(Float64[1:4;]))
    G = reshape(1.0:16.0, 4, 4)
    SA = Symmetric(symparent(A, G, :U))
    SB = Symmetric(symparent(B, G, :U))
    # eigen
    e0,v0 = eigen(A, B)
    e1,v1 = eigen(A, SB)
    e2,v2 = eigen(SA, B)
    e3,v3 = eigen(SA, SB)
    @test e0 ≈ e1 && v0 ≈ v1
    @test e0 ≈ e2 && v0 ≈ v2
    @test e0 ≈ e3 && v0 ≈ v3
    # eigvals
    @test eigvals(A, B) ≈ eigvals(A, SB)
    @test eigvals(A, B) ≈ eigvals(SA, B)
    @test eigvals(A, B) ≈ eigvals(SA, SB)

    ## Complex valued
    A =  [1.0+im 1.0+1.0im 0 0; 1.0+1.0im 2.0+3.0im 1.0+1.0im 0; 0 1.0+2.0im 3.0+4.0im 1.0+5.0im; 0 0 1.0+1.0im 4.0+4.0im]
    AH = A'A
    B =  [2.0+2.0im 1.0+1.0im 4.0+4.0im 3.0+3.0im; 0 3.0+2.0im 1.0+1.0im 3.0+4.0im; 3.0+3.0im 1.0+4.0im 0 0; 0 1.0+2.0im 3.0+1.0im 1.0+1.0im]
    BH = B'B
    HA = Hermitian(hermparent(AH, B, :U))
    HB = Hermitian(hermparent(BH, A, :U))
    # eigen
    e1,v1 = eigen(A, HB)
    @test A*v1 ≈ BH*v1*Diagonal(e1)
    e2,v2 = eigen(HA, B)
    @test AH*v2 ≈ B*v2*Diagonal(e2)
    e3,v3 = eigen(HA, HB)
    @test AH*v3 ≈ BH*v3*Diagonal(e3)
    # eigvals
    @test eigvals(A, BH; sortby=sf) ≈ eigvals(A, HB; sortby=sf)
    @test eigvals(AH, B; sortby=sf) ≈ eigvals(HA, B; sortby=sf)
    @test eigvals(AH, BH; sortby=sf) ≈ eigvals(HA, HB; sortby=sf)
end

@testset "bk-lu-eigen-eigvals" begin
    # Bunchkaufman decomposition based

    # eigenvalue sorting
    sf = x->(imag(x),real(x))

    # Real-valued random matrix
    N = 10
    A = randn(N,N)
    B = randn(N,N)
    BH = (B+B')/2
    HL = Hermitian(hermparent(BH, A, :L), :L)
    HU = Hermitian(hermparent(BH, A, :U), :U)
    # eigen
    e0 = eigvals(A,BH; sortby=sf)
    e,v = eigen(A, bunchkaufman(HL); sortby=sf)
    @test e0 ≈ e
    @test A*v ≈ BH*v*Diagonal(e)
    e,v = eigen(A, bunchkaufman(HU); sortby=sf)
    @test e0 ≈ e
    @test A*v ≈ BH*v*Diagonal(e)
    e,v = eigen(A, lu(HL); sortby=sf)
    @test e0 ≈ e
    @test A*v ≈ BH*v*Diagonal(e)
    e,v = eigen(A, lu(HU); sortby=sf)
    @test e0 ≈ e
    @test A*v ≈ BH*v*Diagonal(e)
    # eigvals
    e0 = eigvals(A,BH; sortby=sf)
    el = eigvals(A, bunchkaufman(HL); sortby=sf)
    eu = eigvals(A, bunchkaufman(HU); sortby=sf)
    @test e0 ≈ el
    @test e0 ≈ eu
    el = eigvals(A, lu(HL); sortby=sf)
    eu = eigvals(A, lu(HU); sortby=sf)
    @test e0 ≈ el
    @test e0 ≈ eu

    # Complex-valued random matrix
    N = 10
    A = complex.(randn(N,N),randn(N,N))
    B = complex.(randn(N,N),randn(N,N))
    BH = (B+B')/2
    HL = Hermitian(hermparent(BH, A, :L), :L)
    HU = Hermitian(hermparent(BH, A, :U), :U)
    # eigen
    e0 = eigvals(A,BH; sortby=sf)
    e,v = eigen(A, bunchkaufman(HL); sortby=sf)
    @test e0 ≈ e
    @test A*v ≈ BH*v*Diagonal(e)
    e,v = eigen(A, bunchkaufman(HU); sortby=sf)
    @test e0 ≈ e
    @test A*v ≈ BH*v*Diagonal(e)
    e,v = eigen(A, lu(HL); sortby=sf)
    @test e0 ≈ e
    @test A*v ≈ BH*v*Diagonal(e)
    e,v = eigen(A, lu(HU); sortby=sf)
    @test e0 ≈ e
    @test A*v ≈ BH*v*Diagonal(e)
    # eigvals
    e0 = eigvals(A,BH; sortby=sf)
    el = eigvals(A, bunchkaufman(HL); sortby=sf)
    eu = eigvals(A, bunchkaufman(HU); sortby=sf)
    @test e0 ≈ el
    @test e0 ≈ eu
    el = eigvals(A, lu(HL); sortby=sf)
    eu = eigvals(A, lu(HU); sortby=sf)
    @test e0 ≈ el
    @test e0 ≈ eu
end

@testset "Hermitian tridiagonal eigen with Complex{Int} elements (#52801)" begin
    # the parent is not Hermitian: its diagonal is not real, and its subdiagonal is not
    # the conjugate of its superdiagonal
    dv, ev = fill(2+5im, 4), fill(3-4im, 3)
    HT = Hermitian(Tridiagonal(ev, dv, ev))
    λ, V = eigen(HT)
    @test HT * V ≈ V * Diagonal(λ)
    HT = Hermitian(Tridiagonal(ComplexF16.(ev), ComplexF16.(dv), ComplexF16.(ev)))
    F = eigen(HT)
    @test F isa Eigen{ComplexF16, Float16, Matrix{ComplexF16}, Vector{Float16}}
    λ, V = F
    @test HT * V ≈ V * Diagonal(λ)
end

@testset "Float16" begin
    R = rand(Float16, 3, 3)
    A = Symmetric(symparent(R*R', R, :U))
    B = eigen(A)
    B32 = eigen(Symmetric(Float32.(A)))
    @test B isa Eigen{Float16, Float16, Matrix{Float16}, Vector{Float16}}
    @test B.values ≈ B32.values
    @test B.vectors ≈ B32.vectors
    R = randn(ComplexF16, 3, 3)
    C = Hermitian(hermparent(R*R', R, :U))
    D = eigen(C)
    D32 = eigen(Hermitian(ComplexF32.(C)))
    @test D isa Eigen{ComplexF16, Float16, Matrix{ComplexF16}, Vector{Float16}}
    @test D.values ≈ D32.values
    @test D.vectors ≈ D32.vectors
    # the vector type depends only on the element type, not on the values
    E = @inferred eigen(Hermitian(ComplexF16[2 1; 1 3]))
    @test E isa Eigen{ComplexF16, Float16, Matrix{ComplexF16}, Vector{Float16}}

    # ensure that different algorithms dispatch correctly
    λ, V = eigen(C; alg=LinearAlgebra.QRIteration())
    @test λ isa Vector{Float16}
    @test C * V ≈ V * Diagonal(λ)
end

@testset "complex Symmetric" begin
    S = Symmetric(rand(ComplexF64,2,2))
    λ, v = eigen(S)
    @test S * v ≈ v * Diagonal(λ)
end

@testset "eigendecomposition Algorithms" begin
    for T in (Float64, ComplexF64, Float32, ComplexF32)
        n = 4
        A = T <: Real ? Symmetric(randn(T, n, n)) : Hermitian(randn(T, n, n))
        d, v = eigen(A)
        for alg in (DivideAndConquer(), QRIteration(), RobustRepresentations())
            @test (@inferred eigvals(A; alg)) ≈ d
            d2, v2 = @inferred eigen(A; alg)
            @test d2 ≈ d
            @test A * v2 ≈ v2 * Diagonal(d2)
        end
    end
end

@testset "eigvecs for specific eigvals" begin
    function testeigvecs(S, vals)
        V = eigvecs(S, vals)
        @test S * V ≈ V * Diagonal(vals)
    end
    for T in (Symmetric, Hermitian)
        S = T(rand(3,3))
        vals = eigvals(S)
        testeigvecs(S, vals)
        testeigvecs(S, vals[1:2])
        testeigvecs(S, @view vals[2:2])
    end
    H = Hermitian(rand(ComplexF64,3,3))
    vals = eigvals(H)
    testeigvecs(H, vals)
    testeigvecs(H, vals[1:2])
    testeigvecs(H, @view vals[2:2])
end

struct UnsupportedAlg <: LinearAlgebra.Algorithm end

@testset "Hermitian eigen corner cases" begin
    H = Hermitian([2.0 1; 5 3])
    λ = eigvals([2.0 1; 1 3])
    @test_throws ArgumentError eigen!(copy(H); alg = UnsupportedAlg())
    @test eigvals!(copy(H), 1:1) ≈ λ[1:1]
    @test eigvals!(copy(H), 0, 10) ≈ λ
    # 1x1 complex Hermitian tridiagonal matrix, whose parent has a non-real diagonal
    T = Hermitian(Tridiagonal(ComplexF64[], ComplexF64[2+3im], ComplexF64[]))
    E = eigen(T)
    @test E.values isa Vector{Float64}
    @test E.values ≈ [2]
    @test T * E.vectors ≈ E.vectors * Diagonal(E.values)
end

end # module TestSymmetricEigen
