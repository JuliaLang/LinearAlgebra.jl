# This file is a part of Julia. License is MIT: https://julialang.org/license

module TestEigen

isdefined(Main, :pruned_old_LA) || @eval Main include("prune_old_LA.jl")

using Test, LinearAlgebra, Random
using LinearAlgebra: BlasComplex, BlasFloat, BlasReal, QRPivoted, UtiAUi!, eigtype

# parents of `Symmetric(A, uplo)` and `Hermitian(A, uplo)` for a symmetric or Hermitian `A`,
# which hold the entries of `B` where the wrapper ignores them, so that reading them shows
symparent(A, B, uplo) = uplo == :U ? A + tril(B, -1) : A + triu(B, 1)
hermparent(A, B, uplo) = symparent(A, B, uplo) + Diagonal(diag(B) .- real.(diag(B)))

n = 10

# Split n into 2 parts for tests needing two matrices
n1 = div(n, 2)
n2 = 2*n1

Random.seed!(12343219)

areal = randn(n,n)/2
aimg  = randn(n,n)/2

@testset for eltya in (Float32, Float64, ComplexF32, ComplexF64, Int)
    aa = eltya == Int ? rand(1:7, n, n) : convert(Matrix{eltya}, eltya <: Complex ? complex.(areal, aimg) : areal)
    asym = aa' + aa                  # symmetric indefinite
    apd  = aa' * aa                 # symmetric positive-definite
    for (a, asym, apd) in ((aa, asym, apd),
                           (view(aa, 1:n, 1:n),
                            view(asym, 1:n, 1:n),
                            view(apd, 1:n, 1:n)))
        ε = εa = eps(abs(float(one(eltya))))

        α = rand(eltya)
        β = rand(eltya)
        eab = eigen(α,β)
        @test eab.values == eigvals(fill(α,1,1),fill(β,1,1))
        @test eab.vectors == eigvecs(fill(α,1,1),fill(β,1,1))

        @testset "non-symmetric eigen decomposition" begin
            d, v = eigen(a)
            for i in 1:size(a,2)
                @test a*v[:,i] ≈ d[i]*v[:,i]
            end
            f = eigen(a)
            @test det(a) ≈ det(f)
            @test inv(a) ≈ inv(f)
            @test isposdef(a) == isposdef(f)
            @test eigvals(f) === f.values

            if all(isreal, eigvals(f))
                @test eigmin(f) == minimum(real, eigvals(f))
                @test eigmax(f) == maximum(real, eigvals(f))
            else
                @test_throws MethodError eigmin(f)
                @test_throws MethodError eigmax(f)
            end

            @test eigvecs(f) === f.vectors
            @test Array(f) ≈ a

            for T in (Tridiagonal(a), Hermitian(Tridiagonal(a), :U), Hermitian(Tridiagonal(a), :L))
                f = eigen(T)
                d, v = f
                for i in 1:size(a,2)
                    @test T*v[:,i] ≈ d[i]*v[:,i]
                end
                @test eigvals(T) ≈ d
                @test det(T) ≈ det(f)
                @test inv(T) ≈ inv(f)
            end

            num_fact = eigen(one(eltya))
            @test num_fact.values[1] == one(eltya)
            h = asym
            @test minimum(real, eigvals(h)) ≈ eigmin(h)
            @test maximum(real, eigvals(h)) ≈ eigmax(h)
            @test eigmin(h) isa real(eigtype(eltya))
            @test eigmax(h) isa real(eigtype(eltya))
            @test_throws DomainError eigmin(a - a')
            @test_throws DomainError eigmax(a - a')
        end
        @testset "symmetric generalized eigenproblem" begin
            if isa(a, Array)
                asym_sg = asym[1:n1, 1:n1]
                a_sg = a[:,n1+1:n2]
            else
                asym_sg = view(asym, 1:n1, 1:n1)
                a_sg = view(a, 1:n, n1+1:n2)
            end
            ASG2 = a_sg'a_sg
            # parents of the wrappers, with entries of `a` where the wrappers ignore them, and
            # views like `asym_sg` in the second iteration
            G = a[1:n1, 1:n1]
            sg(P) = isa(a, Array) ? P : view(P, 1:n1, 1:n1)
            psym = (U = sg(symparent(asym_sg, G, :U)), L = sg(symparent(asym_sg, G, :L)))
            pher = (U = sg(hermparent(asym_sg, G, :U)), L = sg(hermparent(asym_sg, G, :L)))
            pASG2 = (U = sg(hermparent(ASG2, G, :U)), L = sg(hermparent(ASG2, G, :L)))
            f = eigen(asym_sg, ASG2)
            @test asym_sg*f.vectors ≈ (ASG2*f.vectors) * Diagonal(f.values)
            @test f.values ≈ eigvals(asym_sg, ASG2)
            @test prod(f.values) ≈ prod(eigvals(asym_sg/(ASG2))) atol=200ε
            @test eigvecs(asym_sg, ASG2) == f.vectors
            @test eigvals(f) === f.values

            if all(isreal, eigvals(f))
                @test eigmin(f) == minimum(real, eigvals(f))
                @test eigmax(f) == maximum(real, eigvals(f))
            else
                @test_throws MethodError eigmin(f)
                @test_throws MethodError eigmax(f)
            end

            @test eigvecs(f) === f.vectors
            @test_throws FieldError f.Z

            d,v = eigen(asym_sg, ASG2)
            @test d == f.values
            @test v == f.vectors

            # solver for in-place U' \ A / U (#14896)
            if !(eltya <: Integer)
                for atyp in (eltya <: Real ? (Symmetric, Hermitian) : (Hermitian,))
                    for utyp in (UpperTriangular, Diagonal), uplo in (:L, :U)
                        A = atyp((atyp === Symmetric ? psym : pher)[uplo], uplo)
                        U = utyp(ASG2)
                        @test UtiAUi!(copy(A), U) ≈ U' \ asym_sg / U
                    end
                end
            end

            # matrices of different types (#14896)
            D = Diagonal(ASG2)
            for uplo in (:L, :U)
                if eltya <: Real
                    fs = eigen(Symmetric(psym[uplo], uplo), ASG2)
                    @test fs.values ≈ f.values
                    @test abs.(fs.vectors) ≈ abs.(f.vectors)  # may change sign
                    gs = eigen(Symmetric(psym[uplo], uplo), D)
                    @test asym_sg*gs.vectors ≈ (D*gs.vectors) * Diagonal(gs.values)
                end
                fh = eigen(Hermitian(pher[uplo], uplo), ASG2)
                @test fh.values ≈ f.values
                @test abs.(fh.vectors) ≈ abs.(f.vectors)  # may change sign
                gh = eigen(Hermitian(pher[uplo], uplo), D)
                @test asym_sg*gh.vectors ≈ (D*gh.vectors) * Diagonal(gh.values)
                gd = eigen(Matrix(Hermitian(pASG2[uplo], uplo)), D)
                @test ASG2 * gd.vectors ≈ D * gd.vectors * Diagonal(gd.values)
                gd = eigen(Hermitian(Tridiagonal(pASG2[uplo]), uplo), D)
                @test Tridiagonal(ASG2) * gd.vectors ≈ D * gd.vectors * Diagonal(gd.values)
            end
            gd = eigen(D, D)
            @test all(≈(1), gd.values)
            @test D * gd.vectors ≈ D * gd.vectors * Diagonal(gd.values)
            gd = eigen(Matrix(D), D)
            @test D * gd.vectors ≈ D * gd.vectors * Diagonal(gd.values)
            gd = eigen(D, Matrix(D))
            @test D * gd.vectors ≈ D * gd.vectors * Diagonal(gd.values)
            gd = eigen(Tridiagonal(ASG2), Matrix(D))
            @test Tridiagonal(ASG2) * gd.vectors ≈ D * gd.vectors * Diagonal(gd.values)
        end
        @testset "Non-symmetric generalized eigenproblem" begin
            if isa(a, Array)
                a1_nsg = a[1:n1, 1:n1]
                a2_nsg = a[n1+1:n2, n1+1:n2]
            else
                a1_nsg = view(a, 1:n1, 1:n1)
                a2_nsg = view(a, n1+1:n2, n1+1:n2)
            end
            sortfunc = x -> real(x) + imag(x)
            f = eigen(a1_nsg, a2_nsg; sortby = sortfunc)
            @test a1_nsg*f.vectors ≈ (a2_nsg*f.vectors) * Diagonal(f.values)
            @test f.values ≈ eigvals(a1_nsg, a2_nsg; sortby = sortfunc)
            @test prod(f.values) ≈ prod(eigvals(a1_nsg/a2_nsg, sortby = sortfunc)) atol=50000ε
            @test eigvecs(a1_nsg, a2_nsg; sortby = sortfunc) == f.vectors
            @test_throws FieldError f.Z

            g = eigen(a1_nsg, Diagonal(1:n1))
            @test a1_nsg*g.vectors ≈ (Diagonal(1:n1)*g.vectors) * Diagonal(g.values)

            d,v = eigen(a1_nsg, a2_nsg; sortby = sortfunc)
            @test d == f.values
            @test v == f.vectors
        end
    end
end

@testset "eigenvalue computations with NaNs" begin
    for eltya in (NaN16, NaN32, NaN)
        @test_throws(ArgumentError, eigen(fill(eltya, 1, 1)))
        @test_throws(ArgumentError, eigen(fill(eltya, 2, 2)))
        test_matrix = rand(typeof(eltya),3,3)
        test_matrix[1,3] = eltya
        @test_throws(ArgumentError, eigen(test_matrix))
        @test_throws(ArgumentError, eigvals(test_matrix))
        @test_throws(ArgumentError, eigvecs(test_matrix))
        @test_throws(ArgumentError, eigen(Symmetric(test_matrix)))
        @test_throws(ArgumentError, eigvals(Symmetric(test_matrix)))
        @test_throws(ArgumentError, eigvecs(Symmetric(test_matrix)))
        @test_throws(ArgumentError, eigen(Hermitian(test_matrix)))
        @test_throws(ArgumentError, eigvals(Hermitian(test_matrix)))
        @test_throws(ArgumentError, eigvecs(Hermitian(test_matrix)))
        @test_throws(ArgumentError, eigen(Hermitian(complex.(test_matrix))))
        @test_throws(ArgumentError, eigvals(Hermitian(complex.(test_matrix))))
        @test_throws(ArgumentError, eigvecs(Hermitian(complex.(test_matrix))))
        @test eigen(Symmetric(test_matrix, :L)) isa Eigen
        @test eigen(Hermitian(test_matrix, :L)) isa Eigen
    end
end

# test a matrix larger than 140-by-140 for #14174
let aa = rand(200, 200)
    for a in (aa, view(aa, 1:n, 1:n))
        f = eigen(a)
        @test a ≈ f.vectors * Diagonal(f.values) / f.vectors
    end
end

@testset "rational promotion: issue #24935" begin
    A = [1//2 0//1; 0//1 2//3]
    for λ in (eigvals(A), @inferred(eigvals(Symmetric(A))))
        @test λ isa Vector{Float64}
        @test λ ≈ [0.5, 2/3]
    end
end

@testset "text/plain (REPL) printing of Eigen and GeneralizedEigen" begin
    A, B = randn(5,5), randn(5,5)
    e    = eigen(A)
    ge   = eigen(A, B)
    valsstring = sprint((t, s) -> show(t, "text/plain", s), e.values)
    vecsstring = sprint((t, s) -> show(t, "text/plain", s), e.vectors)
    factstring = sprint((t, s) -> show(t, "text/plain", s), e)
    @test factstring == "$(summary(e))\nvalues:\n$valsstring\nvectors:\n$vecsstring"
end

@testset "eigen of an Adjoint" begin
    Random.seed!(4)
    A = randn(3,3)
    @test eigvals(A') == eigvals(copy(A'))
    @test eigen(A')   == eigen(copy(A'))
    @test eigmin(A') == eigmin(copy(A'))
    @test eigmax(A') == eigmax(copy(A'))
end

@testset "equality of eigen factorizations" begin
    A1 = Float32[1 0; 0 2]
    A2 = Float64[1 0; 0 2]
    EA1 = eigen(A1)
    EA2 = eigen(A2)
    @test EA1 == EA2
    @test hash(EA1) == hash(EA2)
    @test isequal(EA1, EA2)

    # trivial RHS to ensure that values match exactly
    B1 = Float32[1 0; 0 1]
    B2 = Float64[1 0; 0 1]
    EA1B1 = eigen(A1, B1)
    EA2B2 = eigen(A2, B2)
    @test EA1B1 == EA2B2
    @test hash(EA1B1) == hash(EA2B2)
    @test isequal(EA1B1, EA2B2)
end

@testset "Float16" begin
    A = Float16[4. 12. -16.; 12. 37. -43.; -16. -43. 98.]
    B = eigen(A)
    B32 = eigen(Float32.(A))
    C = Float16[3 -2; 4 -1]
    D = eigen(C)
    D32 = eigen(Float32.(C))
    F = eigen(complex(C))
    F32 = eigen(complex(Float32.(C)))
    @test B isa Eigen{Float16, Float16, Matrix{Float16}, Vector{Float16}}
    @test B.values isa Vector{Float16}
    @test B.vectors isa Matrix{Float16}
    @test B.values ≈ B32.values
    @test B.vectors ≈ B32.vectors
    @test D isa Eigen{ComplexF16, ComplexF16, Matrix{ComplexF16}, Vector{ComplexF16}}
    @test D.values isa Vector{ComplexF16}
    @test D.vectors isa Matrix{ComplexF16}
    @test D.values ≈ D32.values
    @test D.vectors ≈ D32.vectors
    @test F isa Eigen{ComplexF16, ComplexF16, Matrix{ComplexF16}, Vector{ComplexF16}}
    @test F.values isa Vector{ComplexF16}
    @test F.vectors isa Matrix{ComplexF16}
    @test F.values ≈ F32.values
    @test F.vectors ≈ F32.vectors

    for T in (Float16, ComplexF16)
        D = Diagonal(T[1,2,4])
        A = Array(D)
        B = eigen(A)
        @test B isa Eigen{T, T, Matrix{T}, Vector{T}}
        @test B.values == D.diag
    end
    D = Diagonal(ComplexF16[im,2,4])
    A = Array(D)
    B = eigen(A)
    @test B isa Eigen{ComplexF16, ComplexF16, Matrix{ComplexF16}, Vector{ComplexF16}}
    @test B.values == D.diag
end

@testset "Float16 values match the factorizations" begin
    A = Float16[2 1 0; 1 3 1; 0 1 4]    # symmetric positive definite
    N = Float16[1 2 0; 3 4 1; 0 1 2]    # nonsymmetric, real eigenvalues
    PA = symparent(A, N, :U)  # Hermitian(PA) == A
    for T in (Float16, ComplexF16)
        R = real(T)
        H = Hermitian(T.(PA))
        B = T.(Diagonal(Float16[3, 2, 1]))
        # value-only functions return half precision, like `eigen` and `svd`
        for (v, v32) in ((eigvals(T.(N)), eigvals(eigtype(T).(N))),
                         (eigvals(H), eigvals(Hermitian(eigtype(T).(PA)))),
                         (eigvals(H, 1:2), eigvals(Hermitian(eigtype(T).(PA)), 1:2)),
                         (eigvals(H, 0, 10), eigvals(Hermitian(eigtype(T).(PA)), 0, 10)),
                         (eigvals(T.(N), B), eigvals(eigtype(T).(N), eigtype(T).(B))),
                         (eigvals(H, Hermitian(B)), eigvals(Hermitian(eigtype(T).(PA)), Hermitian(eigtype(T).(B)))),
                         (eigvals(Tridiagonal(T.(A))), eigvals(Tridiagonal(eigtype(T).(A)))),
                         (eigvals(Hermitian(Tridiagonal(T.(PA)))), eigvals(Hermitian(Tridiagonal(eigtype(T).(PA))))),
                         (svdvals(T.(N)), svdvals(eigtype(T).(N))),
                         (svdvals(H), svdvals(Hermitian(eigtype(T).(PA)))),
                         (svdvals(UpperTriangular(T.(N))), svdvals(UpperTriangular(eigtype(T).(N)))),
                         (svdvals(Bidiagonal(T.(N), :U)), svdvals(Bidiagonal(eigtype(T).(N), :U))),
                         (svdvals(T.(N), B), svdvals(eigtype(T).(N), eigtype(T).(B))),
                         (svdvals(T.(N[:, 1])), svdvals(eigtype(T).(N[:, 1]))))
            @test eltype(v) <: Union{Float16, ComplexF16}
            @test v ≈ v32 rtol=1e-2
        end
        @test eigvals(T.(N)) ≈ eigen(T.(N)).values
        @test eigvals(H) ≈ eigen(H).values
        @test svdvals(T.(N)) ≈ svd(T.(N)).S
        @test eigmax(H) isa Float16
        @test eigmin(T.(A)) isa Float16
        @test eigmax(H) ≈ maximum(eigvals(H))
        # factorizations with index ranges, intervals, or a second matrix
        for F in (eigen(H, 1:2), eigen(H, 0, 10), eigen(T.(N), B), eigen(H, Hermitian(B)))
            @test eltype(F.values) <: Union{Float16, ComplexF16}
            @test eltype(F.vectors) <: Union{Float16, ComplexF16}
        end
        @test eigen(H, 1:2).values ≈ eigvals(H, 1:2)
        # generalized problem with a dense or an indefinite diagonal right-hand side
        for B2 in (Matrix(B), T.(Diagonal(Float16[3, -2, 1])))
            F = eigen(T.(N), B2)
            @test eltype(F.values) <: Union{Float16, ComplexF16}
            @test T.(N) * F.vectors ≈ B2 * F.vectors * Diagonal(F.values) rtol=1e-2
            @test eltype(eigvals(T.(N), B2)) <: Union{Float16, ComplexF16}
        end
    end
    S = SymTridiagonal(Float16[2, 3, 4], Float16[1, 1])
    S32 = SymTridiagonal(Float32[2, 3, 4], Float32[1, 1])
    for (v, v32) in ((eigvals(S), eigvals(S32)), (eigvals(S, 1:2), eigvals(S32, 1:2)),
                     (eigvals(S, 0, 10), eigvals(S32, 0, 10)), (eigen(S).values, eigen(S32).values),
                     (eigen(S, 1:2).values, eigen(S32, 1:2).values), (eigen(S, 0, 10).values, eigen(S32, 0, 10).values))
        @test v isa Vector{Float16}
        @test v ≈ v32 rtol=1e-2
    end
    @test eigen(S).vectors isa Matrix{Float16}
    @test eigmax(S) isa Float16
    # mixed precision promotes as before
    @test eigvals(A, Float64.(A)) isa Vector{Float64}
    @test eigvals(A, Int.(Matrix(I, 3, 3))) isa Vector{Float16}
    @test svdvals(A, Float32.(A)) isa Vector{Float32}
end

@testset "complex eigen inference (#52289)" begin
    A = ComplexF64[1.0 0.0; 0.0 8.0]
    λ, v = @inferred eigen(A)
    @test λ == [1.0, 8.0]
end

@testset "memory allocation with range given (#1425)" begin
    A = Hermitian(Float64[1 2 3; 2 4 5; 3 5 1])
    e, V = eigen(A, -5, 1) # should only get 2 eigenvalues/ eigenvectors
    V1 = copy(V)
    @test Base.summarysize(V) == Base.summarysize(V1)
end

@testset "truncated eigen checks" begin
    A = Symmetric([4.0 2.0; 2.0 3.0])
    F = eigen(A, 1:1)
    @test_throws ArgumentError det(F)
    @test_throws ArgumentError inv(F)
    @test_throws ArgumentError isposdef(F)
end

@testset "abstract eltypes are promoted according to the stored values (#287)" begin
    # the working precision is determined by the stored values, not by `eltype(A)` alone
    A = Real[1.0 big(floatmax(Float64))+1; 1.0 big(1.0)]
    @test LinearAlgebra.eigtype(A) === BigFloat
    @test LinearAlgebra.eigtype(Real[1 2f0; 3 4]) === Float32
    @test LinearAlgebra.eigtype(Real[1 2; 3 4]) === Float64
    @test LinearAlgebra.eigtype(Any[1 2.0; 3 4]) === Float64
    @test LinearAlgebra.eigtype(Matrix{Real}(undef, 0, 0)) === Float64
    # results agree with those for the corresponding concretely typed matrix
    for (A, Ac) in ((Real[1 2f0; 3 4], Float32[1 2; 3 4]),
                    (Any[1 2.0; 3 4], [1.0 2; 3 4]))
        @test eigvals(A) == eigvals(Ac)
        @test eltype(eigen(A).vectors) === eltype(eigen(Ac).vectors)
        @test svdvals(A) == svdvals(Ac)
        @test schur(A).T == schur(Ac).T
        @test hessenberg(A).H == hessenberg(Ac).H
        @test exp(A) == exp(Ac)
    end
    # complex values in a `Number` matrix used to throw an `InexactError`
    A = Number[1 im; 1 2]
    Ac = ComplexF64[1 im; 1 2]
    @test eigvals(A) == eigvals(Ac)
    @test eigen(A).vectors == eigen(Ac).vectors
    @test schur(A).T == schur(Ac).T
    @test svdvals(A) == svdvals(Ac)
    @test eigvals(Real[1 2; 3 4], Number[1 0; 0 im]) == eigvals([1.0 2; 3 4], ComplexF64[1 0; 0 im])
    @test eigvals(Hermitian(Number[2 im; 5 2])) == eigvals(Hermitian(ComplexF64[2 im; -im 2]))
    @test eigvals(Symmetric(Real[2 1; 5 2f0])) == eigvals(Symmetric(Float32[2 1; 1 2]))
    # values in the triangle that is not referenced by the wrapper do not affect the result
    S = Symmetric(Real[2.0 1; 1 2])
    S.data[2,1] = big(7)
    @test LinearAlgebra.eigtype(S) === Float64
    @test eigvals(S) == eigvals(Symmetric([2.0 1; 1 2]))
    @test eigvals(Matrix{Real}(undef, 0, 0)) == Float64[]
end

@testset "complex matrices yield complex eigenvalues (#974)" begin
    for T in (ComplexF32, ComplexF64, Complex{Int})
        S = eigtype(T)
        D = T[1 0; 0 2]    # diagonal
        H = T[1 1; 1 2]    # hermitian
        G = T[1 2; 3 4]    # neither
        P = T[2 0; 0 1]    # positive definite
        for A in (D, H, G)
            F = @inferred eigen(A)
            @test F.values isa Vector{S}
            @test A * F.vectors ≈ F.vectors * Diagonal(F.values)
            @test @inferred(eigvals(A)) isa Vector{S}
            @test eigvals(A) ≈ F.values
            F = @inferred eigen(A, P)
            @test F.values isa Vector{S}
            @test A * F.vectors ≈ P * F.vectors * Diagonal(F.values)
            @test @inferred(eigvals(A, P)) isa Vector{S}
            @test eigvals(A, P) ≈ F.values
            if T <: BlasComplex
                @test @inferred(eigvals!(copy(A))) isa Vector{T}
                @test eigen!(copy(A)).values isa Vector{T}
                @test @inferred(eigvals!(copy(A), copy(P))) isa Vector{T}
                @test eigen!(copy(A), copy(P)).values isa Vector{T}
            end
        end
        # the hermitian fast path returns exactly real values
        @test all(isreal, eigvals(H))
        HH = Hermitian(T[1+3im 1; 5 2])  # == Hermitian(H)
        HP = Hermitian(T[2 0; 4 1])      # == Hermitian(P)
        @test eigvals(H) == eigvals(HH)
        @test eigvals(HH) isa Vector{real(S)}
        @test eigen(HH).values isa Vector{real(S)}
        @test eigmin(H) isa real(S)
        @test eigmax(H) isa real(S)
        @test eigmin(H) ≈ eigmin(HH)
        @test eigmax(H) ≈ eigmax(HH)
        @test eigmin(eigen(H)) === minimum(eigvals(HH))
        @test eigmax(eigen(H, P)) ≈ maximum(eigvals(HH, HP))
        # non-Hermitian complex matrices throw even if their computed eigenvalues happen to
        # be real (G's are), as whether they are exactly real is subject to rounding
        @test_throws DomainError eigmax(G)
        @test_throws DomainError eigmin(G)
    end
    @test @inferred(eigvals(1.0 + 0im)) === 1.0 + 0im
    @test eigvals(2.0) === 2.0
    @test eigmax(1.0 + 0im) === 1.0
    @test_throws DomainError eigmax(1.0 + 1im)
    @test eigen(ComplexF16[1 0; 0 2]).values isa Vector{ComplexF16}
    @test eigen(ComplexF16[1 1; 1 2]).vectors isa Matrix{ComplexF16}
    @test eigen(Float16[1 1; 1 2]).values isa Vector{Float16}
end

@testset "generalized eigenproblem and Schur form with Infs and NaNs" begin
    # LAPACK's generalized eigenvalue and Schur routines may take very long to fail for them,
    # return wrong results or corrupt memory, so they are rejected beforehand
    @testset for elty in (Float64, ComplexF64), x in (NaN, Inf)
        A = elty[1 2 0; x 2 2; 0 1 3]
        B = elty[2 1 0; 1 2 1; 0 1 2]
        for (X, Y) in ((A, B), (B, A))
            @test_throws ArgumentError eigvals(X, Y)
            @test_throws ArgumentError eigen(X, Y)
            @test_throws ArgumentError schur(X, Y)
            # called only for LAPACK older than 3.6
            @test_throws ArgumentError LAPACK.ggev!('N', 'V', copy(X), copy(Y))
            @test_throws ArgumentError LAPACK.gges!('V', 'V', copy(X), copy(Y))
        end
    end
    # xGGEV wrote to the column after the eigenvectors for a NaN eigenvalue (#1808)
    @test_throws ArgumentError eigen([NaN 2; 1 2], [2.0 1; 1 2])
    @test_throws ArgumentError eigen([Inf 2; 1 2], [2.0 1; 1 2])
end

@testset "eigtype" begin
    # at least single precision, complex inputs stay complex
    for (T, S) in (Bool => Float64, Int8 => Float64, Int => Float64, UInt8 => Float64, Rational{Int} => Float64,
                   Float16 => Float32, Float32 => Float32, Float64 => Float64, BigFloat => BigFloat,
                   ComplexF16 => ComplexF32, ComplexF32 => ComplexF32, Complex{Int} => ComplexF64,
                   Complex{Rational{Int}} => ComplexF64, Complex{BigFloat} => Complex{BigFloat})
        @test eigtype(T) === S
    end
    # for abstract element types, the stored values are taken into account
    @test eigtype(Number[1, 2.0f0]) === Float32
end

end # module TestEigen
