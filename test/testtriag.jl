# This file is a part of Julia. License is MIT: https://julialang.org/license

using Test, LinearAlgebra
using LinearAlgebra: BlasFloat, errorbounds, full!, transpose!,
    UpperOrUnitUpperTriangular, LowerOrUnitLowerTriangular, UnitUpperOrUnitLowerTriangular,
    UpperOrLowerTriangular

check_uplo(::Any, ::Any, ::Any) = false
check_uplo(::typeof(==), ::UpperOrUnitUpperTriangular, ::UpperOrUnitUpperTriangular) = true
check_uplo(::typeof(==), ::LowerOrUnitLowerTriangular, ::LowerOrUnitLowerTriangular) = true
check_uplo(::typeof(!=), ::UpperOrUnitUpperTriangular, ::LowerOrUnitLowerTriangular) = true
check_uplo(::typeof(!=), ::LowerOrUnitLowerTriangular, ::UpperOrUnitUpperTriangular) = true

# `copy` of a triangular matrix with a strided parent leaves the entries that the wrapper
# ignores uninitialized; copying the whole parent keeps them deterministic in tests of
# methods that should not read them
tricopy(A::T) where {T<:UpperOrLowerTriangular} = T(copy(parent(A)))

# Random triangular test matrix: random bits for `Bool`, small integers for `Int`, and a
# well-conditioned Cholesky factor for floating-point element types. The parent is a full
# matrix with random entries in the triangle that the wrapper ignores, and for the unit
# triangular types its diagonal is not unit, so that methods reading these entries fail.
function rand_triangular(t, uplo, elty, n)
    A = if elty == Bool
        B = rand(Bool, n, n)
        # a nonzero diagonal keeps the non-unit matrices nonsingular
        B[diagind(B)] .= t in (UpperTriangular, LowerTriangular)
        B
    elseif elty == Int
        rand(2:7, n, n)
    else
        U = cholesky(randn(elty, n, n) |> t -> t't).U
        R = randn(elty, n, n)
        uplo === :U ? U + tril(R, -1) : U' + triu(R, 1)
    end
    return t(A)
end

# The following test block tries to call all methods in base/linalg/triangular.jl in order for a combination of input element types. Keep the ordering when adding code.
function test_triangular(elty1_types)
    n = 9
    @testset for elty1 in elty1_types
        # Begin loop for first Triangular matrix
        @testset for (t1, uplo1) in ((UpperTriangular, :U),
            (UnitUpperTriangular, :U),
            (LowerTriangular, :L),
            (UnitLowerTriangular, :L))

            # Construct test matrix
            A1 = rand_triangular(t1, uplo1, elty1, n)
            M1 = Matrix(A1)
            @test t1(A1) === A1
            @test t1{elty1}(A1) === A1
            # test the ctor works for AbstractMatrix
            symm = Symmetric(rand(elty1 == Bool ? Bool : Int8, n, n))
            t1s = t1{elty1}(symm)
            @test typeof(t1s) == t1{elty1,Symmetric{elty1,Matrix{elty1}}}
            t1t = t1{elty1}(t1(rand(elty1 == Bool ? Bool : Int8, n, n)))
            @test typeof(t1t) == t1{elty1,Matrix{elty1}}

            # Convert
            @test convert(AbstractMatrix{elty1}, A1) == A1
            @test convert(Matrix, A1) == A1
            @test t1{elty1}(convert(AbstractMatrix{elty1}, A1)) == A1
            # to the same wrapper type with a different element type
            eltyw = promote_type(elty1, Float64)
            @test convert(t1{eltyw,Matrix{eltyw}}, A1)::t1{eltyw,Matrix{eltyw}} == A1
            @test convert(t1{eltyw}, A1)::t1{eltyw} == A1

            # full!
            B = tricopy(A1)
            @test full!(B) === parent(B) == M1

            # similar
            simA1 = similar(A1)
            @test isa(simA1, t1)
            @test eltype(simA1) == eltype(A1)
            simA1Int = similar(A1, Int)
            @test isa(simA1Int, t1)
            @test eltype(simA1Int) == Int
            @test isa(similar(A1, (3, 2)), Matrix{eltype(A1)})
            @test isa(similar(A1, Int, (3, 2)), Matrix{Int})

            #copyto!
            copyto!(simA1, A1)
            @test simA1 == A1

            # getindex
            let mA1 = M1
                # linear indexing
                for i in 1:length(A1)
                    @test A1[i] == mA1[i]
                end
                # cartesian indexing
                for i in 1:size(A1, 1), j in 1:size(A1, 2)
                    @test A1[i, j] == mA1[i, j]
                end
            end
            @test isa(A1[2:4, 1], Vector)


            # setindex! (and copy)
            A1c = copy(A1)
            for i = 1:size(A1, 1)
                for j = 1:size(A1, 2)
                    if A1 isa UpperOrUnitUpperTriangular
                        if i > j
                            A1c[i, j] = 0
                            @test_throws ArgumentError A1c[i, j] = 1
                        elseif i == j && A1 isa UnitUpperTriangular
                            A1c[i, j] = 1
                            @test_throws ArgumentError A1c[i, j] = 0
                        else
                            A1c[i, j] = 0
                            @test A1c[i, j] == 0
                        end
                    else
                        if i < j
                            A1c[i, j] = 0
                            @test_throws ArgumentError A1c[i, j] = 1
                        elseif i == j && A1 isa UnitLowerTriangular
                            A1c[i, j] = 1
                            @test_throws ArgumentError A1c[i, j] = 0
                        else
                            A1c[i, j] = 0
                            @test A1c[i, j] == 0
                        end
                    end
                end
            end

            # istril/istriu
            if A1 isa LowerOrUnitLowerTriangular
                @test istril(A1)
                @test !istriu(A1)
                @test istriu(A1')
                @test istriu(transpose(A1))
                @test !istril(A1')
                @test !istril(transpose(A1))
            else
                @test istriu(A1)
                @test !istril(A1)
                @test istril(A1')
                @test istril(transpose(A1))
                @test !istriu(A1')
                @test !istriu(transpose(A1))
            end
            M = copy(parent(A1))
            for trans in (adjoint, transpose), k in -1:1
                triu!(M, k)
                @test istril(trans(M), -k) == istril(copy(trans(M)), -k) == true
            end
            M = copy(parent(A1))
            for trans in (adjoint, transpose), k in 1:-1:-1
                tril!(M, k)
                @test istriu(trans(M), -k) == istriu(copy(trans(M)), -k) == true
            end

            #tril/triu
            if A1 isa LowerOrUnitLowerTriangular
                @test tril(A1, 0) == A1
                @test tril(A1, -1) == LowerTriangular(tril(M1, -1))
                @test tril(A1, 1) == t1(tril(tril(M1, 1)))
                A1tril = tril(A1, -n - 2)
                @test iszero(A1tril) && size(A1tril) == size(A1)
                @test tril(A1, n) == A1
                @test triu(A1, 0) == t1(Diagonal(diagview(A1)))
                @test triu(A1, -1) == t1(tril(triu(A1.data, -1)))
                A1triu = triu(A1, 1)
                @test iszero(A1triu) && size(A1triu) == size(A1)
                @test triu(A1, -n) == A1
                A1triu = triu(A1, n + 2)
                @test iszero(A1triu) && size(A1triu) == size(A1)
            else
                @test triu(A1, 0) == A1
                @test triu(A1, 1) == UpperTriangular(triu(M1, 1))
                @test triu(A1, -1) == t1(triu(triu(M1, -1)))
                @test triu(A1, -n) == A1
                A1triu = triu(A1, n + 2)
                @test iszero(A1triu) && size(A1triu) == size(A1)
                @test tril(A1, 0) == t1(Diagonal(diagview(A1)))
                @test tril(A1, 1) == t1(triu(tril(A1.data, 1)))
                A1tril = tril(A1, -1)
                @test iszero(A1tril) && size(A1tril) == size(A1)
                @test iszero(A1tril) && size(A1tril) == size(A1)
                @test tril(A1, n) == A1
            end

            # factorize
            @test factorize(A1) == A1

            # [c]transpose[!] (test views as well, see issue #14317)
            # transpose
            @test copy(transpose(A1)) == transpose(M1)
            A1ctr = transpose!(tricopy(A1))
            @test A1ctr == transpose(A1)
            @test typeof(A1ctr).name == typeof(transpose(A1)).name
            # adjoint
            @test copy(A1') == M1'
            A1cadj = adjoint!(tricopy(A1))
            @test A1cadj == adjoint(A1)
            @test typeof(A1cadj).name == typeof(adjoint(A1)).name

            let vrange = 1:n-1, viewA1 = t1(view(A1.data, vrange, vrange))
                MviewA1 = Matrix(viewA1)
                # transpose
                @test copy(transpose(viewA1)) == transpose(MviewA1)
                # adjoint
                @test copy(viewA1') == MviewA1'
                # transpose!
                @test transpose!(t1(view(tricopy(A1).data, vrange, vrange))) == transpose(viewA1)
                # adjoint!
                @test adjoint!(t1(view(tricopy(A1).data, vrange, vrange))) == adjoint(viewA1)
            end

            # diag
            @test diag(A1) == diagview(M1)

            # tr
            @test tr(A1)::(elty1 == Bool ? Int : eltype(A1)) == tr(M1)

            # real
            @test real(A1) == real(M1)
            @test imag(A1) == imag(M1)
            @test isreal(imag(A1))
            @test abs.(A1) == abs.(M1)

            # zero
            if A1 isa UpperTriangular || A1 isa LowerTriangular
                Z = zero(A1)
                @test iszero(Z) && size(Z) == size(A1)
            end

            # Unary operations
            @test -A1 == -M1

            # copy and copyto! (test views as well, see issue #14317)
            @test copy(A1) == M1
            A1trc = copy(transpose(A1))
            B = similar(A1trc)
            copyto!(B, A1trc)
            @test B == A1trc
            B = similar(A1)
            copyto!(B, A1)
            @test B == A1
            let vrange = 1:n-1, viewA1 = t1(view(A1.data, vrange, vrange))
                # copy
                @test copy(viewA1) == Matrix(viewA1)
                # copyto!
                B = similar(viewA1)
                copyto!(B, viewA1)
                @test B == viewA1
                viewA1trc = copy(transpose(viewA1))
                B = similar(viewA1trc)
                copyto!(B, viewA1trc)
                @test B == transpose(viewA1)
            end

            #exp/log
            if eltype(A1) ∈ (Float32, Float64, ComplexF32, ComplexF64)
                @test exp(Matrix(log(A1))) ≈ A1
            end

            # scale
            if (A1 isa UpperTriangular || A1 isa LowerTriangular)
                unitt = istriu(A1) ? UnitUpperTriangular : UnitLowerTriangular
                # in-place scaling must keep the results representable in eltype(A1)
                cr = eltype(A1) == Bool ? true : eltype(A1) == Int ? 2 : 0.5
                β = eltype(A1) == Bool ? true : 2
                ci = cr * im
                if eltype(A1) <: Real
                    A1tmp = tricopy(A1)
                    rmul!(A1tmp, cr)
                    @test A1tmp == cr * A1
                    A1tmp .= A1
                    lmul!(cr, A1tmp)
                    @test A1tmp == cr * A1
                    A2tmp = unitt(A1)
                    mul!(A1tmp, A2tmp, cr)
                    @test A1tmp == cr * A2tmp
                    mul!(A1tmp, cr, A2tmp)
                    @test A1tmp == cr * A2tmp

                    A1tmp .= A1
                    @test mul!(A1tmp, A2tmp, cr, 0, β) == β*A1
                    A1tmp .= A1
                    @test mul!(A1tmp, cr, A2tmp, 0, β) == β*A1
                else
                    A1tmp = tricopy(A1)
                    rmul!(A1tmp, ci)
                    @test A1tmp == ci * A1
                    A1tmp .= A1
                    lmul!(ci, A1tmp)
                    @test A1tmp == ci * A1
                    A2tmp = unitt(A1)
                    mul!(A1tmp, ci, A2tmp)
                    @test A1tmp == ci * A2tmp
                    mul!(A1tmp, A2tmp, ci)
                    @test A1tmp == A2tmp * ci
                end
            end

            # generalized dot
            for eltyb in (Float32, Float64, BigFloat, ComplexF32, ComplexF64, Complex{BigFloat})
                b1 = convert(Vector{eltyb}, (eltype(A1) <: Complex ? real(A1) : A1) * fill(1.0, n))
                b2 = oftype(b1, (eltype(A1) <: Complex ? real(A1) : A1) * randn(n))
                @test dot(b1, A1, b2) ≈ dot(A1'b1, b2) atol = sqrt(max(eps(real(float(one(eltype(A1))))), eps(real(float(one(eltype(b1))))))) * n * n
            end

            # Binary operations
            @test A1 * 0.5 == M1 * 0.5
            @test 0.5 * A1 == 0.5 * M1
            @test A1 / 0.5 == M1 / 0.5
            @test 0.5 \ A1 == 0.5 \ M1

            # inversion
            invA1 = inv(A1)
            M1lu = lu(M1)
            @test invA1 ≈ inv(M1lu)
            @test invA1 ≈ inv(M1) # issue #11298
            @test isa(invA1, t1)
            # make sure the call to LAPACK works right
            if eltype(A1) <: BlasFloat
                @test LinearAlgebra.inv!(tricopy(A1)) ≈ inv(lu(M1))
            end

            # Determinant
            M1lu = lu(M1lu)
            @test det(A1) ≈ det(M1lu) atol = sqrt(eps(real(float(one(eltype(A1)))))) * n * n
            @test logdet(A1) ≈ logdet(M1lu) atol = sqrt(eps(real(float(one(eltype(A1)))))) * n * n
            lada, ladb = logabsdet(A1)
            flada, fladb = logabsdet(M1lu)
            @test lada ≈ flada atol = sqrt(eps(real(float(one(eltype(A1)))))) * n * n
            @test ladb ≈ fladb atol = sqrt(eps(real(float(one(eltype(A1)))))) * n * n

            # Matrix square root
            @test sqrt(A1) |> (t -> (t * t)::typeof(t)) ≈ A1

            # naivesub errors
            @test_throws DimensionMismatch ldiv!(A1, Vector{eltype(A1)}(undef, n + 1))

            # eigenproblems
            if !(eltype(A1) in (BigFloat, Complex{BigFloat})) # Not handled yet
                vals, vecs = eigen(A1)
                if (A1 isa UpperTriangular || A1 isa LowerTriangular) && eltype(A1) != Int # Cannot really handle degenerate eigen space and Int matrices will probably have repeated eigenvalues.
                    @test vecs * Diagonal(vals) ≈ A1 * vecs atol = sqrt(eps(float(real(one(vals[1]))))) * (opnorm(A1, Inf) * n)^2
                end
            end

            # Condition number tests - can be VERY approximate
            if eltype(A1) <: BlasFloat
                for p in (1.0, Inf)
                    @test cond(A1, p) ≈ cond(A1, p) atol = (cond(A1, p) + cond(A1, p))
                end
                @test cond(A1, 2) == cond(M1, 2)
            end

            if !(eltype(A1) in (BigFloat, Complex{BigFloat})) # Not implemented yet
                svd(A1)
                eltype(A1) <: BlasFloat && svd!(copy(A1))
                svdvals(A1)
            end

            @test ((A1 * A1)::t1) ≈ M1 * M1
            @test ((A1 / A1)::t1) ≈ M1 / M1
            @test ((A1 \ A1)::t1) ≈ M1 \ M1

            # Begin loop for second Triangular matrix
            @testset for elty2 in push!(Set((ComplexF32, Int)), eltype(A1))
                # Only test methods for the same element type and a single combination of mixed element types
                # to avoid too much compilation
                if eltype(A1) ∉ (elty2, ComplexF32, Int)
                    continue
                end
                @testset for (t2, uplo2) in ((UpperTriangular, :U),
                    (UnitUpperTriangular, :U),
                    (LowerTriangular, :L),
                    (UnitLowerTriangular, :L))

                    A2 = rand_triangular(t2, uplo2, elty2, n)
                    M2 = Matrix(A2)
                    # Convert
                    if eltype(A1) <: Real && !(eltype(A2) <: Integer)
                        @test convert(AbstractMatrix{eltype(A2)}, A1) == t1(convert(Matrix{eltype(A2)}, A1.data))
                    elseif eltype(A2) <: Real && !(eltype(A1) <: Integer)
                        @test_throws InexactError convert(AbstractMatrix{eltype(A2)}, A1) == t1(convert(Matrix{eltype(A2)}, A1.data))
                    end

                    # Binary operations
                    @test A1 + A2 == M1 + M2
                    @test A1 - A2 == M1 - M2
                    @test kron(A1, A2) == kron(M1, M2)

                    # Triangular-Triangular multiplication and division
                    A1_mul_A2 = A1 * A2
                    A1_rdiv_A2 = A1 / A2
                    A1_ldiv_A2 = A1 \ A2
                    @test A1_mul_A2 ≈ M1 * M2
                    @test transpose(A1) * A2 ≈ transpose(M1) * M2
                    @test transpose(A1) * adjoint(A2) ≈ transpose(M1) * adjoint(M2)
                    @test adjoint(A1) * transpose(A2) ≈ adjoint(M1) * transpose(M2)
                    @test A1'A2 ≈ M1'M2
                    @test A1 * transpose(A2) ≈ M1 * transpose(M2)
                    @test A1 * A2' ≈ M1 * M2'
                    @test transpose(A1) * transpose(A2) ≈ transpose(M1) * transpose(M2)
                    @test A1'A2' ≈ M1'M2'
                    @test A1_rdiv_A2 ≈ M1 / M2
                    @test A1_ldiv_A2 ≈ M1 \ M2
                    if A1 isa UpperOrUnitUpperTriangular && A2 isa UpperOrUnitUpperTriangular
                        if A1 isa UnitUpperTriangular && A2 isa UnitUpperTriangular
                            @test A1_mul_A2 isa UnitUpperTriangular
                            @test A1_rdiv_A2 isa UnitUpperTriangular
                            eltype(A1) == Int && eltype(A2) == Int && @test eltype(A1_rdiv_A2) == Int
                            @test A1_ldiv_A2 isa UnitUpperTriangular
                            eltype(A1) == Int && eltype(A2) == Int && @test eltype(A1_ldiv_A2) == Int
                        else
                            @test A1_mul_A2 isa UpperTriangular
                            @test A1_rdiv_A2 isa UpperTriangular
                            eltype(A1) == Int && eltype(A2) == Int && A2 isa UnitUpperTriangular && @test eltype(A1_rdiv_A2) == Int
                            @test A1_ldiv_A2 isa UpperTriangular
                            eltype(A1) == Int && eltype(A2) == Int && A1 isa UnitUpperTriangular && @test eltype(A1_ldiv_A2) == Int
                        end
                    elseif A1 isa LowerOrUnitLowerTriangular && A2 isa LowerOrUnitLowerTriangular
                        if A1 isa UnitLowerTriangular && A2 isa UnitLowerTriangular
                            @test A1_mul_A2 isa UnitLowerTriangular
                            @test A1_rdiv_A2 isa UnitLowerTriangular
                            eltype(A1) == Int && eltype(A2) == Int && @test eltype(A1_rdiv_A2) == Int
                            @test A1_ldiv_A2 isa UnitLowerTriangular
                            eltype(A1) == Int && eltype(A2) == Int && @test eltype(A1_ldiv_A2) == Int
                        else
                            @test A1_mul_A2 isa LowerTriangular
                            @test A1_rdiv_A2 isa LowerTriangular
                            eltype(A1) == Int && eltype(A2) == Int && A2 isa UnitLowerTriangular && @test eltype(A1_rdiv_A2) == Int
                            @test A1_ldiv_A2 isa LowerTriangular
                            eltype(A1) == Int && eltype(A2) == Int && A1 isa UnitLowerTriangular && @test eltype(A1_ldiv_A2) == Int
                        end
                    end
                    offsizeA = Matrix{Float64}(I, n + 1, n + 1)
                    @test_throws DimensionMismatch offsizeA / A2
                    @test_throws DimensionMismatch offsizeA / transpose(A2)
                    @test_throws DimensionMismatch offsizeA / A2'
                    @test_throws DimensionMismatch offsizeA * A2
                    @test_throws DimensionMismatch offsizeA * transpose(A2)
                    @test_throws DimensionMismatch offsizeA * A2'
                    @test_throws DimensionMismatch transpose(A2) * offsizeA
                    @test_throws DimensionMismatch A2' * offsizeA
                    @test_throws DimensionMismatch A2 * offsizeA
                    if (check_uplo(==, A1, A2) && eltype(A1) == eltype(A2) ∉ (Int, Bool) && !(A1 isa UnitUpperOrUnitLowerTriangular))
                        @test rdiv!(tricopy(A1), A2)::t1 ≈ A1 / A2 ≈ M1 / M2
                        @test ldiv!(A2, tricopy(A1))::t1 ≈ A2 \ A1 ≈ M2 \ M1
                    end
                    if (check_uplo(!=, A1, A2) && eltype(A1) == eltype(A2) ∉ (Int, Bool) && !(A2 isa UnitUpperOrUnitLowerTriangular))
                        @test lmul!(adjoint(A1), tricopy(A2)) ≈ A1' * A2 ≈ M1' * M2
                        @test lmul!(transpose(A1), tricopy(A2)) ≈ transpose(A1) * A2 ≈ transpose(M1) * M2
                        @test ldiv!(adjoint(A1), tricopy(A2)) ≈ A1' \ A2 ≈ M1' \ M2
                        @test ldiv!(transpose(A1), tricopy(A2)) ≈ transpose(A1) \ A2 ≈ transpose(M1) \ M2
                    end
                    if (check_uplo(!=, A1, A2) && eltype(A1) == eltype(A2) ∉ (Int, Bool) && !(A1 isa UnitUpperOrUnitLowerTriangular))
                        @test rmul!(tricopy(A1), adjoint(A2)) ≈ A1 * A2' ≈ M1 * M2'
                        @test rmul!(tricopy(A1), transpose(A2)) ≈ A1 * transpose(A2) ≈ M1 * transpose(M2)
                        @test rdiv!(tricopy(A1), adjoint(A2)) ≈ A1 / A2' ≈ M1 / M2'
                        @test rdiv!(tricopy(A1), transpose(A2)) ≈ A1 / transpose(A2) ≈ M1 / transpose(M2)
                    end
                end
            end

            @testset for eltyB in push!(Set((ComplexF32,)), eltype(A1))
                # Only test methods for the same element type and a single combination of mixed element types
                # to avoid too much compilation
                if eltype(A1) ∉ (eltyB, ComplexF32, Int)
                    continue
                end

                B = eltyB == Bool ? rand(Bool, n, n) :
                    convert(Matrix{eltyB}, (eltype(A1) <: Complex ? real(A1) : A1) * fill(1.0, n, n))

                Tri = Tridiagonal(rand(eltype(B), n - 1), rand(eltype(B), n), rand(eltype(B), n - 1))
                C = Matrix{Base.promote_op(LinearAlgebra.matprod, eltype(A1), eltype(B))}(undef, n, n)
                mul!(C, Tri, A1)
                @test C ≈ Tri * M1
                Tri = Tridiagonal(rand(eltype(B), n - 1), rand(eltype(B), n), rand(eltype(B), n - 1))
                mul!(C, A1, Tri)
                @test C ≈ M1 * Tri

                bcol1 = B[:, 1]

                # Triangular-dense Matrix/vector multiplication
                @test A1 * bcol1 ≈ M1 * bcol1
                @test A1 * B ≈ M1 * B
                @test transpose(A1) * bcol1 ≈ transpose(M1) * bcol1
                @test A1'bcol1 ≈ M1'bcol1
                @test transpose(A1) * B ≈ transpose(M1) * B
                @test A1'B ≈ M1'B
                @test A1 * transpose(B) ≈ M1 * transpose(B)
                @test adjoint(A1) * transpose(B) ≈ M1' * transpose(B)
                @test transpose(A1) * adjoint(B) ≈ transpose(M1) * adjoint(B)
                @test A1 * B' ≈ M1 * B'
                @test B * A1 ≈ B * M1
                @test transpose(bcol1) * A1 ≈ transpose(bcol1) * M1
                @test bcol1'A1 ≈ bcol1'M1
                @test transpose(B) * A1 ≈ transpose(B) * M1
                @test transpose(B) * adjoint(A1) ≈ transpose(B) * M1'
                @test adjoint(B) * transpose(A1) ≈ adjoint(B) * transpose(M1)
                @test B'A1 ≈ B'M1
                @test B * transpose(A1) ≈ B * transpose(M1)
                @test B * A1' ≈ B * M1'
                @test transpose(bcol1) * transpose(A1) ≈ transpose(bcol1) * transpose(M1)
                @test bcol1'A1' ≈ bcol1'M1'
                @test transpose(B) * transpose(A1) ≈ transpose(B) * transpose(M1)
                @test B'A1' ≈ B'M1'

                if eltype(B) == eltype(A1) != Bool # sums of Bools don't fit into Bool storage
                    Bsim = similar(B)
                    @test mul!(Bsim, A1, B) ≈ M1 * B
                    @test mul!(Bsim, A1, adjoint(B)) ≈ M1 * B'
                    @test mul!(Bsim, A1, transpose(B)) ≈ M1 * transpose(B)
                    @test mul!(Bsim, adjoint(A1), adjoint(B)) ≈ M1' * B'
                    @test mul!(Bsim, transpose(A1), transpose(B)) ≈ transpose(M1) * transpose(B)
                    @test mul!(Bsim, transpose(A1), adjoint(B)) ≈ transpose(M1) * B'
                    @test mul!(Bsim, adjoint(A1), transpose(B)) ≈ M1' * transpose(B)
                    @test mul!(Bsim, adjoint(A1), B) ≈ M1' * B
                    @test mul!(Bsim, transpose(A1), B) ≈ transpose(M1) * B
                    # test also vector methods
                    bcol1sim = similar(bcol1)
                    @test mul!(bcol1sim, A1, bcol1) ≈ M1 * bcol1
                    @test mul!(bcol1sim, adjoint(A1), bcol1) ≈ M1' * bcol1
                    @test mul!(bcol1sim, transpose(A1), bcol1) ≈ transpose(M1) * bcol1
                end
                #error handling
                Ann, Bmm, bm = A1, Matrix{eltype(B)}(undef, n + 1, n + 1), Vector{eltype(B)}(undef, n + 1)
                @test_throws DimensionMismatch lmul!(Ann, bm)
                @test_throws DimensionMismatch rmul!(Bmm, Ann)
                @test_throws DimensionMismatch lmul!(transpose(Ann), bm)
                @test_throws DimensionMismatch lmul!(adjoint(Ann), bm)
                @test_throws DimensionMismatch rmul!(Bmm, adjoint(Ann))
                @test_throws DimensionMismatch rmul!(Bmm, transpose(Ann))

                # ... and division
                @test A1 \ bcol1 ≈ M1 \ bcol1
                @test A1 \ B ≈ M1 \ B
                @test transpose(A1) \ bcol1 ≈ transpose(M1) \ bcol1
                @test A1' \ bcol1 ≈ M1' \ bcol1
                @test transpose(A1) \ B ≈ transpose(M1) \ B
                @test A1' \ B ≈ M1' \ B
                @test A1 \ transpose(B) ≈ M1 \ transpose(B)
                @test A1 \ B' ≈ M1 \ B'
                @test transpose(A1) \ transpose(B) ≈ transpose(M1) \ transpose(B)
                @test A1' \ B' ≈ M1' \ B'
                Ann, bm = A1, Vector{eltype(A1)}(undef, n + 1)
                @test_throws DimensionMismatch Ann \ bm
                @test_throws DimensionMismatch Ann' \ bm
                @test_throws DimensionMismatch transpose(Ann) \ bm
                if A1 isa UpperTriangular || A1 isa LowerTriangular
                    @test_throws SingularException ldiv!(t1(zeros(eltype(A1), n, n)), fill(eltype(B)(1), n))
                    @test_throws SingularException ldiv!(t1(zeros(eltype(A1), n, n)), fill(eltype(B)(1), n, 2))
                    @test_throws SingularException rdiv!(fill(eltype(B)(1), n, n), t1(zeros(eltype(A1), n, n)))
                end
                @test B / A1 ≈ B / M1
                @test B / transpose(A1) ≈ B / transpose(M1)
                @test B / A1' ≈ B / M1'
                @test transpose(B) / A1 ≈ transpose(B) / M1
                @test B' / A1 ≈ B' / M1
                @test transpose(B) / transpose(A1) ≈ transpose(B) / transpose(M1)
                @test B' / A1' ≈ B' / M1'

                # Error bounds
                !(eltype(A1) in (BigFloat, Complex{BigFloat})) && !(eltype(B) in (BigFloat, Complex{BigFloat})) && errorbounds(A1, A1 \ B, B)
            end
        end
    end
end
