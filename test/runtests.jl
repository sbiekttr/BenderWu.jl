using Test
using BenderWu
using Aqua

# Energy corrections ε[l+1], l = 0:N, from Rayleigh–Schrödinger perturbation
# theory with harmonic-oscillator ladder matrix elements; independent of BW.
function rs_energies(vc, ν, N)
    ω = sqrt(2 * vc[1])
    # Each order raises the level by at most 3 (x³ at order 1), so every path
    # contributing to ε_N stays at or below level ν + 3N/2: truncation is exact.
    D = ν + 3N ÷ 2 + 1
    x(v) = [(k > 1 ? sqrt((k-1) / (2ω)) * v[k-1] : 0.0) +
            (k < D ? sqrt(k / (2ω)) * v[k+1] : 0.0) for k in 1:D]
    ψ = [zeros(D) for _ in 0:N]
    ψ[1][ν+1] = 1
    ε = zeros(N + 1)
    ε[1] = ω * (ν + 1/2)
    for l in 1:N
        r = zeros(D)
        for n in 1:min(l, length(vc) - 1)
            v = ψ[l-n+1]
            for _ in 1:n+2
                v = x(v)
            end
            r .+= vc[n+1] .* v
        end
        ε[l+1] = r[ν+1]
        for n in 1:l-1
            r .-= ε[n+1] .* ψ[l-n+1]
        end
        for k in 0:D-1
            k == ν || (ψ[l+1][k+1] = -r[k+1] / (ω * (k - ν)))
        end
    end
    return ε
end

@testset "BenderWu" begin

    pot = Potential([0.5, 0.0, 1.0])  # quartic oscillator: V = x²/2 + x⁴, ω = 1

    @testset "Constructor" begin
        # Validation: empty, nonpositive ω², non-real, abstract eltype, nonfinite,
        # overflowing ω, irrational rational ω.
        @test_throws ArgumentError Potential(Float64[])
        @test_throws ArgumentError Potential([0.0, 0.0, 1.0])
        @test_throws ArgumentError Potential([0//1, 0//1, 1//1])
        @test_throws ArgumentError Potential([-0.5, 0.0, 1.0])
        @test_throws ArgumentError Potential(ComplexF64[1.0 + 0im, 0.0, 1.0])
        @test_throws ArgumentError Potential(Real[1//2, 0, 1])   # issue #18
        @test_throws ArgumentError Potential(Rational[1//2, 0//1, 1//1])
        @test_throws ArgumentError Potential([0.5, NaN, 1.0])
        @test_throws ArgumentError Potential([0.5, 0.0, Inf])
        @test_throws ArgumentError Potential([1//2, 1//0, 1//1])
        @test_throws ArgumentError Potential([1e308, 0.0, 1.0])
        @test_throws ArgumentError Potential([1//3, 0//1, 1//1])
        @test_throws ArgumentError Potential([1//4, 0//1, 1//1])  # 2·(1/4) = 1/2
        # Normalization: Int → Float64, BigInt → BigFloat, Rational{Int} → Rational{BigInt}.
        pot_i = Potential([1, 0, 1])
        @test eltype(pot_i.vcoeffs) == Float64
        @test pot_i.ω ≈ √2
        @test eltype(Potential(big.([1, 0, 1])).vcoeffs) == BigFloat
        @test eltype(Potential([1//2, 0, 1]).vcoeffs) == Rational{BigInt}
        # The potential owns a copy of its coefficients, also for views.
        src = [0.5, 0.0, 1.0]
        pot_owned = Potential(src)
        src[3] = 5.0
        @test ε_l(pot_owned, 0, 2) == 0.75
        pot_v = Potential(@view src[1:end])
        @test pot_v.vcoeffs isa Vector{Float64} && pot_v.vcoeffs == src
        # Pairs: order-independent, duplicates accumulate without overflow.
        @test Potential([4 => 1.0, 2 => 0.5]).vcoeffs == [0.5, 0.0, 1.0]
        @test Potential([2 => 0.25, 2 => 0.25, 4 => 1.0]).vcoeffs == [0.5, 0.0, 1.0]
        @test Potential([2 => 1//2, 4 => typemax(Int)//1, 4 => 1//1]).vcoeffs[3] ==
              big(typemax(Int)) + 1
        @test_throws ArgumentError Potential(Pair{Int,Float64}[])
        @test_throws ArgumentError Potential([1 => 1.0, 2 => 0.5])
        @test_throws ArgumentError Potential(Pair{Int,Real}[2 => 1//2, 4 => 1])
    end

    @testset "Exact energies: analytic and literature values" begin
        pot_r = Potential([1//2, 0//1, 1//1])
        # ε₀ = ν + 1/2 and ε₂ = ⟨ν|x⁴|ν⟩ = (6ν² + 6ν + 3)/4.
        @test [ε_l(pot_r, ν, 0) for ν in 0:2] == [1//2, 3//2, 5//2]
        @test [ε_l(pot_r, ν, 2) for ν in 0:2] == [3//4, 15//4, 39//4]
        # Ground-state coefficients from Bender & Wu, Phys. Rev. D 7, 1620 (1973);
        # BW index l = 2k for the quartic. Order 14 also guards against overflow.
        @test find_epoly(pot_r,  8)[1] == -30885 // 128
        @test find_epoly(pot_r, 10)[1] == 916731 // 256
        @test find_epoly(pot_r, 12)[1] == -65518401 // 1024
        @test find_epoly(pot_r, 14)[1] == 2723294673 // 2048
    end

    @testset "First physical corrections for higher monomials" begin
        # l is the BW recursion index: a single x^p has its first correction at
        # l = p - 2. Mixed potentials break this: in x²/2 + x⁶ + x⁸ the x⁸ term
        # contributes at l = 6 although 6 mod 4 ≠ 0.
        pot6 = Potential([2 => 1//2, 6 => 1])
        pot8 = Potential([2 => 1//2, 8 => 1])
        pot68 = Potential([2 => 1//2, 6 => 1, 8 => 1])
        @test iszero(ε_l(pot6, 0, 2))
        @test ε_l(pot6, 0, 4) == 15//8
        @test all(iszero(ε_l(pot8, 0, l)) for l in (2, 4))
        @test ε_l(pot8, 0, 6) == 105//16
        @test ε_l(pot68, 0, 6) == 105//16
        @test find_epoly(pot6, 2) == zeros(Rational{BigInt}, 3)
        @test find_epoly(pot8, 4) == zeros(Rational{BigInt}, 4)
        # 6 passes the gcd check for orders 4 and 10 but cannot be formed.
        pot6_12 = Potential([2 => 1//2, 6 => 1, 12 => 1])
        @test find_epoly(pot6_12, 6) == zeros(Rational{BigInt}, 5)
        # ν = 4 checks the polynomial outside the sample at ν = 0 and 1.
        @test evaluate_epoly(4, find_epoly(pot6, 4)) == ε_l(pot6, 4, 4)
    end

    @testset "Pure harmonic potential at an excited level" begin
        # ω = 3/2; max_k is 0 for l > 0, but the ν = 3 boundary row is still written.
        pot_h = Potential([9//8])
        @test max_k(pot_h, 3, 4) == 0
        @test ε_l(pot_h, 3, 0) == 21//4
        @test iszero(ε_l(pot_h, 3, 2))
        @test find_epoly(pot_h, 0) == [3//4, 3//2]
        Akl, ε = initialize_Akl_eps(pot_h, 3, 4)
        fill_Akl!(Akl, ε, pot_h, 3, 4)
        @test ε == [21//4, 0, 0, 0, 0]
        @test Akl[4, 1] == 1
    end

    @testset "Energies agree with independent Rayleigh–Schrödinger reference" begin
        # Issue #25: guards the recurrence kernels against an independent method.
        # Covers excited levels, odd terms, sextic + octic, and ω = 2. Both
        # sides are Float64; measured relative errors are below 1e-15.
        N = 8
        for vc in ([0.5, 0.0, 1.0],
                   [2.0, 1/3, -1/5, 1/7, 1/11],
                   [0.5, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0]), ν in 0:3
            pot_v = Potential(vc)
            Akl, ε = initialize_Akl_eps(pot_v, ν, N)
            fill_Akl!(Akl, ε, pot_v, ν, N)
            @test all(isapprox(a, b; rtol = 1e-12)
                      for (a, b) in zip(ε, rs_energies(vc, ν, N)))
            @test energy_coeffs(pot_v, ν, N) == ε
        end
    end

    @testset "Solver entry points agree" begin
        # One potential per gcd d of the active indices: harmonic (0),
        # cubic+quartic (1), quartic (2), quintic (3), sextic (4),
        # sextic+octic (2 from {4, 6}).
        # For quartic+nonic the degree bound drops from 12 to 9 between
        # orders 6 and 7 (before adding ν), and orders 1, 3 and 5 vanish.
        # Buffers are pre-filled with junk, so skipped cells must be reset to
        # zero. A_kl and ε_l solve separately up to their own order, so they
        # check that truncation leaves lower orders unchanged; A_kl also checks
        # its structural-zero shortcuts against the solver.
        pots = [
            [1//2],
            [1//2, 1//1, 1//1],
            [1//2, 0//1, 1//1],
            [1//2, 0//1, 0//1, 1//1],
            [1//2, 0//1, 0//1, 0//1, 1//1],
            [1//2, 0//1, 0//1, 0//1, 1//1, 0//1, 1//1],
            [1//2, 0//1, 1//1, 0//1, 0//1, 0//1, 0//1, 1//1],
        ]
        maxorder = 12
        for vc in pots, ν in 0:3
            pot_vc = Potential(vc)
            Akl, ε = initialize_Akl_eps(pot_vc, ν, maxorder)
            fill!(Akl, 7//1); fill!(ε, 7//1)
            fill_Akl!(Akl, ε, pot_vc, ν, maxorder)
            @test all(Akl[k+1, l+1] == A_kl(pot_vc, ν, k, l)
                      for k in 0:size(Akl, 1)-1, l in 0:maxorder)
            @test all(ε[l+1] == ε_l(pot_vc, ν, l) for l in 0:maxorder)
            @test eigenstate_coeffs(pot_vc, ν, maxorder) == Akl
            # Independent of the moment solver: the k = ν boundary condition of
            # the Bender-Wu recurrence must give the same energies.
            @test all(ε[l+1] == BenderWu._eps_update(Akl, pot_vc, ν, l) for l in 2:2:maxorder)
        end
        # Layout and element type for every supported numeric type.
        for p in (pot, Potential([1//2, 0//1, 1//1]), Potential(BigFloat.([1//2, 0, 1])))
            Akl = eigenstate_coeffs(p, 2, 4)
            @test size(Akl) == (13, 5)
            @test eltype(Akl) == eltype(p.vcoeffs)
            @test Akl[1, 1] == -1//2   # Hermite-like zeroth-order column for ν = 2
            @test all(Akl[k+1, l+1] == A_kl(p, 2, k, l) for k in 0:12, l in 0:4)
            ε = energy_coeffs(p, 2, 4)
            @test eltype(ε) == eltype(p.vcoeffs)
            @test ε == [ε_l(p, 2, l) for l in 0:4]
        end
    end

    @testset "Integer wave-function solver matches the generic recurrence" begin
        # Rational potentials have their own _fill_Akl!. The generic method must
        # give the same table: ω ≠ 1, negative and fractional couplings, gaps.
        for vc in ([1//2], [9//8, 1//3, -2//7], [1//72, 0//1, 1//5, -3//4], [1//2, 0//1, 0//1, 1//1, 0//1, 1//1]), ν in (0, 1, 6)
            p = Potential(vc)
            Akl = eigenstate_coeffs(p, ν, 11)
            A, ε = initialize_Akl_eps(p, ν, 11)
            plan = BenderWu._iterative_plan(BenderWu._relative_degrees(p, 11))
            invoke(BenderWu._fill_Akl!, Tuple{Any, Any, Potential, Any, Any}, A, ε, p, ν, plan)
            @test Akl == A
            @test ε == energy_coeffs(p, ν, 11)
        end
    end

    @testset "Energies from moments" begin
        exact(vc, ν, N) = energy_coeffs(Potential(Rational{BigInt}.(vc)), ν, N)
        close(a, b) = all(isapprox(x, y; rtol = 8 * eps(eltype(a)) * length(a)) for (x, y) in zip(a, b))
        # ω ≠ 1, fractional and negative couplings: compare with the energies
        # from the wave function, as above.
        for vc in ([9//8, 1//3, -2//7], [1//72, 0//1, 1//5, -3//4], [2//1, 1//3, -1//5, 1//7, 1//11]), ν in (0, 3)
            Akl = eigenstate_coeffs(Potential(vc), ν, 10)
            ε = energy_coeffs(Potential(vc), ν, 10)
            @test all(ε[l+1] == BenderWu._eps_update(Akl, Potential(vc), ν, l) for l in 2:2:10)
        end
        # Issue #69: Float64 stays accurate at high levels, where the energies
        # of the Bender-Wu recurrence have no correct digit. fill_Akl! agrees.
        for vc in ([0.5, 0.0, 1.0], [0.5, 1.0, 1.0]), ν in (30, 100)
            @test close(energy_coeffs(Potential(vc), ν, 20), exact(vc, ν, 20))
            Akl, ε = initialize_Akl_eps(Potential(vc), ν, 20)
            fill_Akl!(Akl, ε, Potential(vc), ν, 20)
            @test ε == energy_coeffs(Potential(vc), ν, 20)
        end
        # Issue #68: exact energies at high levels, against the polynomial
        # sampled at ν ≤ 3.
        pot_m = Potential([1//2, 1//1, 1//1])
        @test ε_l(pot_m, 10^6, 10) == evaluate_epoly(big(10)^6, find_epoly(pot_m, 10))
        # Scaling: the unscaled moments or couplings overflow in each case, but
        # the energies are representable.
        for (vc, N) in [([0.5, 0.0, 1/128], 298), ([0.5, 0.0, 1e308], 2),
                        (Float32[0.5, 0.0, 1.0], 52), (Float16[0.5, 0.0, 1.0], 10)]
            @test close(energy_coeffs(Potential(vc), 0, N), exact(vc, 0, N))
        end
        # Weak couplings, whose energies must not depend on the orders requested.
        for (vc, N, Nmax) in [([0.5, 0.0, 1/128], 298, 510), ([0.5, 0.0, 1e-4], 200, 200),
                              (Float32[0.5, 0.0, 1/128], 50, 80), ([0.5, 1e-8, 1e-3], 20, 60)]
            @test close(energy_coeffs(Potential(vc), 0, Nmax)[1:N+1], exact(vc, 0, N))
        end
        # Couplings too far apart: ε₂ needs only the weak ones, alone or squared.
        # The energies come from BigFloat, with one warning per call.
        warning = (:warn, r"too far apart .* for Float64.* BigFloat")
        for vc in ([0.5, 0.0, 1e-200, 0.0, 1e300], [0.5, 1e-100, 0.0, 0.0, 1e300])
            p = Potential(vc)
            ε = @test_logs warning energy_coeffs(p, 0, 4)
            @test ε isa Vector{Float64} && close(ε, exact(vc, 0, 4))
            Akl, ε_fill = initialize_Akl_eps(p, 0, 4)
            @test_logs warning fill_Akl!(Akl, ε_fill, p, 0, 4)
            @test ε_fill == ε
            @test close(@test_logs(energy_coeffs(p, 0, 2)), exact(vc, 0, 2))
        end
        # The same with equal couplings but very different powers.
        p = Potential([2 => 128.0, 5 => 2.0^29, 130 => 2.0^29])
        @test @test_logs(warning, ε_l(p, 0, 128)) ≈ last(exact(p.vcoeffs, 0, 128))
        # find_epoly warns once for all levels.
        p = Potential([2 => 0.5, 3 => 1e-200, 6 => 1e300])
        epoly = find_epoly(Potential(Rational{BigInt}.(p.vcoeffs)), 6)
        for threaded in (false, true)
            @test @test_logs(warning, find_epoly(p, 6; threaded)) ≈ epoly
        end
        # Nothing is left to switch to for BigFloat. The buffers stay untouched.
        p = Potential([2 => big(0.5), 4 => ldexp(big(1.0), -2^62 + 10), 6 => ldexp(big(1.0), 2^62 - 10)])
        Akl, ε = fill!.(initialize_Akl_eps(p, 0, 4), 7)
        @test_throws "too far apart" fill_Akl!(Akl, ε, p, 0, 4)
        @test all(==(7), Akl) && all(==(7), ε)
        # x⁵ only enters in pairs, from order 6 on, so it must not affect the scale.
        @test ε_l(Potential([0.5, 0.0, 1e-100, 1e300]), 0, 4) ≈ -2.625e-200
        # ε_l needs only its own order. An exact zero needs no BigFloat.
        @test @test_logs(ε_l(Potential([0.5, 0.0, 1e-200, 0.0, 1e300]), 0, 4)) ≈ 1.875e300
        @test iszero(@test_logs(ε_l(Potential([0.5, 6.0, 66.0]), 0, 2)))
        # Nor does ε₂(0) = 0 here, because the tiny x⁶ enters only from order 4 on.
        for T in (Float64, BigFloat)
            p = Potential(T[0.5, 3, 16.5, 0, floatmin(T)])
            @test @test_logs(energy_coeffs(p, 0, 4)) == [ε_l(p, 0, l) for l in 0:4]
            @test @test_logs(energy_polynomials(p, 4)) == [find_epoly(p, l) for l in 0:4]
        end
        # Float32 and Float16 have too little range for the scaled recurrence.
        for (vc, ν, l) in [(Float32[0.5, 0.0, 1/512], 100, 80), (Float16[0.5, 0.0, 1/512], 100, 12)]
            @test ε_l(Potential(vc), ν, l) ≈ last(exact(vc, ν, l))
        end
        # Float16: m(m-1)(m-2) and 2ν+1 overflow, the energies do not.
        @test ε_l(Potential([2 => Float16(32), 44 => Float16(1)]), 0, 42) ≈ prod(big.(1:2:43)) // big(16)^22 rtol = 0.01
        @test ε_l(Potential(Float16[0.5, 0.0, 1/16384]), 20000, 2) ≈ 36622.925 rtol = 0.01
        # First-order energy 3v₄/(4ω²) = 3/4 at extreme frequencies.
        @test ε_l(Potential([5e239, 0.0, 1e240]), 0, 2) ≈ 0.75
        @test ε_l(Potential([5e-241, 0.0, 1e-240]), 0, 2) ≈ 0.75
        # First order in x^1294, ⟨0|x^1294|0⟩ = 1293!!/2^647: m(m-1)(m-2)
        # overflows Int32.
        @test ε_l(Potential([2 => 1//2, 1294 => 1//1]), 0, 1292) == prod(big.(1:2:1293)) // big(2)^647
        # Terms beyond the requested order must not contribute.
        @test ε_l(Potential([2 => 1//2, 4 => 1//1, 1002 => 1//1000003]), 0, 4) == -21//8
        # Other real types use the unscaled recurrence.
        p = Potential([1.0, 0.3, 0.7])
        plan = invoke(BenderWu._energy_plan, Tuple{Potential, Int, Int}, p, 2, 12)
        @test plan.unscale(BenderWu._scaled_energies(plan, 2)[end], 12) ≈ ε_l(p, 2, 12) rtol = 1e-13
        @test plan.level(typemax(Int)) ≈ 2.0^64 / p.ω   # 4e₀ = (2ν+1)/ω without integer overflow
    end

    @testset "A_kl stays finite where ε_l overflows" begin
        # Issue #65: ε_l overflows Float64 well below order 240. This top
        # monomial at order 240 has the value 1/120!.
        @test A_kl(Potential([0.5, 0.0, 4.0]), 0, 480, 240) ≈ 1 / factorial(big(120))
    end

    @testset "Exact coefficients from the former recursive solver" begin
        # Independent oracle: values computed by the recursive path at 117401b.
        # Covers excited levels below and above ν, and sparse active orders.
        sparse35 = Potential([1//2, 0//1, 0//1, 1//1, 0//1, 1//1])            # {3, 5}
        sparse27 = Potential([1//2, 0//1, 1//1, 0//1, 0//1, 0//1, 0//1, 1//1]) # {2, 7}
        mixed = Potential([1//2, 1//1, 1//1])                                   # {1, 2}
        @test A_kl(sparse35, 3, 1, 6) == -323907//128
        @test A_kl(sparse27, 2, 11, 7) == -1//9
        @test A_kl(mixed, 2, 0, 6) == 17022791//8192
        @test A_kl(mixed, 2, 9, 5) == -754499//725760
        @test ε_l(mixed, 1, 6) == 143755//128
        @test ε_l(sparse35, 3, 10) == -35759331//128
    end

    @testset "Potential prints its coefficients only" begin
        @test repr(Potential([0.5, 0.0, 1.0])) == "Potential([0.5, 0.0, 1.0])"
    end

    @testset "Boundary values" begin
        # Documented boundary conditions on A_{k,l}^(ν); negative k and l are
        # valid boundary arguments of the recurrence.
        for ν in 0:3
            @test A_kl(pot, ν, ν, 0) == 1.0
            @test A_kl(pot, ν, ν + 1, 0) == 0.0
            @test A_kl(pot, ν, ν, 2) == 0.0
            @test A_kl(pot, ν, -1, 0) == 0.0
            @test A_kl(pot, ν, 0, -1) == 0.0
            @test A_kl(pot, ν, max_k(pot, ν, 2) + 1, 2) == 0.0
        end
        @test max_k(pot, 2, 0) == 2
        @test max_k(pot, 2, 2) == 6
        @test iszero(ε_l(pot, 2, 3))
        @test iszero(ε_l(Potential([0.5, 1.0, 1.0]), 2, 3))
    end

    @testset "Negative levels and orders are rejected" begin
        # Issue #20: public queries validate ν and orders before any shortcut.
        @test_throws ArgumentError ε_l(pot, -1, 0)
        @test_throws ArgumentError ε_l(pot, 0, -1)
        @test_throws ArgumentError ε_l(pot, 0, -2)
        @test_throws ArgumentError A_kl(pot, -1, 0, 0)
        @test_throws ArgumentError max_k(pot, -1, 2)
        @test_throws ArgumentError max_k(pot, 0, -2)
        @test_throws ArgumentError find_epoly(pot, -1)
        @test_throws ArgumentError find_epoly(pot, -2)
        @test_throws ArgumentError energy_polynomials(pot, -1)
        @test_throws ArgumentError initialize_Akl_eps(pot, -1, 4)
    end

    @testset "find_epoly and evaluate_epoly" begin
        # Coefficient recovery is ill-conditioned, so round trips at integer ν
        # do not test accuracy; compare every coefficient with the exact result.
        # The mixed x³ + x⁴ case is the worse-conditioned one.
        for (v, l) in [([1//2, 0//1, 1//1], 30), ([1//2, 1//1, 1//1], 20)]
            e_r  = find_epoly(Potential(v), l)
            e_bf = setprecision(BigFloat, 256) do
                find_epoly(Potential(BigFloat.(v)), l)
            end
            @test eltype(e_bf) == BigFloat
            @test length(e_bf) == length(e_r)
            @test all(isapprox(a, BigFloat(b); rtol = BigFloat(10)^-30)
                      for (a, b) in zip(e_bf, e_r))
        end
        # Reflection-based sampling keeps the quartic fit accurate at order 20.
        e_f = find_epoly(pot, 20)
        e_r = find_epoly(Potential([1//2, 0//1, 1//1]), 20)
        @test length(e_f) == length(e_r)
        @test all(isapprox(a, Float64(b); rtol = 1e-10) for (a, b) in zip(e_f, e_r))

        # Layout and element type for every supported numeric type.
        @test find_epoly(pot, 0) ≈ [0.5, 1.0]
        for p in (pot, Potential([1//2, 0//1, 1//1]), Potential(BigFloat.([1//2, 0, 1])))
            T = eltype(p.vcoeffs)
            # ε₂(ν) = 3/4 + 3ν/2 + 3ν²/2, also at a non-integer level.
            epoly = find_epoly(p, 2)
            @test epoly == [3//4, 3//2, 3//2]
            @test evaluate_epoly(2, epoly) isa T
            @test evaluate_epoly(T(1//2), epoly) == 15//8
            # Odd orders are exact zeros sized like the even layout (order ÷ 2 + 2).
            odd = find_epoly(p, 5)
            @test odd == zeros(T, 4) && eltype(odd) == T
        end
        @test_throws ArgumentError evaluate_epoly(0, Float64[])
        @test (@test_deprecated find_epoly(2, pot)) == find_epoly(pot, 2)
    end

    @testset "energy_polynomials matches find_epoly at every order" begin
        # Harmonic, quartic, cubic+quartic with ω ≠ 1, quintic (first even order
        # is 6), sextic+octic. The odd maxorder ends on a vanishing order.
        for vc in ([9//8], [1//2, 0//1, 1//1], [9//8, 1//3, -2//7], [1//2, 0//1, 0//1, 1//1],
                   [1//2, 0//1, 0//1, 0//1, 1//1, 0//1, 1//1]), threaded in (false, true)
            p = Potential(vc)
            epolys = energy_polynomials(p, 21; threaded)
            @test epolys isa Vector{Vector{Rational{BigInt}}}
            @test epolys == [find_epoly(p, l) for l in 0:21]
        end
        @test energy_polynomials(pot, 0) == [[0.5, 1.0]]
        # Floats: the scales of the solver depend on maxorder, but they are powers
        # of two, so the results are identical. In the first case, orders near
        # maxorder overflow, which must not affect the lower ones.
        for (vc, N, orders) in [([0.5, 1.0, 1.0], 300, 0:6:96), ([0.5, 1e-8, 1e-3], 120, 0:6:120),
                                (Float32[0.5, 0.0, 1/128], 80, 0:6:36)]
            p = Potential(vc)
            epolys = energy_polynomials(p, N)
            @test all(epolys[l+1] == find_epoly(p, l) for l in orders)
        end
        setprecision(BigFloat, 128) do
            setrounding(BigFloat, RoundDown) do
                p = Potential(BigFloat.([1//2, 1, 1]))
                @test energy_polynomials(p, 14; threaded=true) == [find_epoly(p, l) for l in 0:14]
            end
        end
        # The strong x⁶ enters at order 4 and sets the scales, so ε₂, which needs
        # only the weak x⁴, underflows: one warning for all levels, and accurate
        # results for both orders.
        p = Potential([0.5, 0.0, 1e-200, 0.0, 1e300])
        exact = energy_polynomials(Potential(Rational{BigInt}.(p.vcoeffs)), 4)
        for threaded in (false, true)
            epolys = @test_logs (:warn, r"too far apart") energy_polynomials(p, 4; threaded)
            @test all(isapprox.(epolys, exact; rtol = 1e-14))
        end
        # Here only ε₆ underflows. ε₄ is close to floatmax and rounds to Inf in
        # BigFloat, so it must keep the result of the shared solve.
        p = Potential([2 => 49/128, 6 => 9.175725375859737e306, 8 => 1.0])
        epolys = @test_logs (:warn, r"too far apart") energy_polynomials(p, 6)
        @test all(isfinite, epolys[5]) && epolys[5] == find_epoly(p, 4)
        @test epolys[7] ≈ find_epoly(Potential(Rational{BigInt}.(p.vcoeffs)), 6)
    end

    @testset "Threaded polynomial sampling" begin
        p = Potential([2 => 1//2, 3 => -1, 4 => 1//2])
        for l in (12, 14)
            epoly = find_epoly(p, l; threaded=true)
            @test epoly == find_epoly(p, l)
            # Check both reflection parities at a level outside the sample.
            @test evaluate_epoly(8, epoly) == ε_l(p, 8, l)
        end
        setprecision(BigFloat, 128) do
            setrounding(BigFloat, RoundDown) do
                p_bf = Potential(BigFloat.([1//2, 1, 1]))
                @test find_epoly(p_bf, 14; threaded=true) == find_epoly(p_bf, 14)
            end
        end
    end

    @testset "epoly_taylor_derivatives" begin
        # ds[k] = k! · c_k, with k! > typemax(Int64) from k = 21 on.
        expected = [factorial(big(k)) * (k + 1) for k in 1:22]
        for epoly in ([big(c)//1 for c in 1:23], BigFloat.(1:23), Float64.(1:23))
            ds = epoly_taylor_derivatives(epoly)
            @test ds isa typeof(epoly)
            @test ds == eltype(epoly).(expected)
        end
        # The output type comes from all coefficients, not just the first.
        ds = epoly_taylor_derivatives(Real[1, 0.5])
        @test ds isa Vector{Float64} && ds == [0.5]
        # Float64 results must not depend on the BigFloat working precision.
        @test setprecision(() -> last(epoly_taylor_derivatives([zeros(14); 1.0])), BigFloat, 24) == factorial(14)
        # Subnormal coefficients keep their digits. 171! overflows Float64, but
        # these derivatives do not.
        tiny = nextfloat(0.0)
        @test epoly_taylor_derivatives([0.0, tiny]) == [tiny]
        @test last(epoly_taylor_derivatives([zeros(171); tiny])) ≈ Float64(factorial(big(171)) * big(tiny))
        @test all(iszero, epoly_taylor_derivatives(zeros(200)))
        @test last(epoly_taylor_derivatives([zeros(171); 1e-300])) ≈ Float64(factorial(big(171)) * big"1e-300")
        # Integer overflow throws instead of wrapping around.
        @test epoly_taylor_derivatives([1, 2, 3]) == [2, 6]
        @test_throws InexactError epoly_taylor_derivatives([zeros(Int, 20); 5])
        @test_throws ArgumentError epoly_taylor_derivatives(Float64[])
    end

    @testset "clear_cache! is a deprecated no-op" begin
        @test (@test_deprecated clear_cache!(pot)) === pot
    end

    @testset "BigFloat potential is bound to its construction context" begin
        # Issues #7 and #21: ω must not leak across precisions.
        pot_64 = setprecision(64) do
            p = Potential(BigFloat.([0.5, 0.0, 1.0]))
            ε_l(p, 0, 4)
            p
        end
        setprecision(256) do
            @test_throws ArgumentError ε_l(pot_64, 0, 4)
            @test_throws ArgumentError A_kl(pot_64, 0, 2, 2)
            @test_throws ArgumentError fill_Akl!(initialize_Akl_eps(pot_64, 0, 4)..., pot_64, 0, 4)
            @test_throws ArgumentError eigenstate_coeffs(pot_64, 0, 4)
            @test_throws ArgumentError find_epoly(pot_64, 4)
            @test_throws ArgumentError find_epoly(pot_64, 3)
            @test_throws ArgumentError energy_polynomials(pot_64, 0)
            @test precision(ε_l(Potential(BigFloat.([0.5, 0.0, 1.0])), 0, 4)) == 256
            # Fixed-precision types have no context to bind to.
            @test ε_l(pot, 0, 2) == 3/4
        end
        # BigInt inputs promoted to BigFloat bind to the same context.
        pot_bigint = setprecision(() -> Potential(big.([1, 0, 1])), 64)
        setprecision(256) do
            @test_throws ArgumentError ε_l(pot_bigint, 0, 2)
        end
        # ω keeps the construction precision (non-unit ω).
        pot_ω = setprecision(() -> Potential(BigFloat.([1.0, 0.0, 1.0])), 64)
        setprecision(64) do
            @test precision(ε_l(pot_ω, 0, 4)) == 64
            @test precision(pot_ω.ω) == 64
        end
        pot_bf = Potential(BigFloat.([0.5, 0.0, 1.0]))
        setrounding(BigFloat, RoundUp) do
            @test_throws ArgumentError ε_l(pot_bf, 0, 2)
            @test_throws ArgumentError find_epoly(pot_bf, 3)
        end
    end

    @testset "fill_Akl! buffers" begin
        # Issue #4: reusing buffers from ν = 2 for ν = 0 left stale entries.
        # A larger buffer reused across a change of potential, level and order
        # matches a fresh run in the computed region and is zero elsewhere.
        pot_big = Potential([0.5, 1.0, 1.0])
        Akl, ε_arr = initialize_Akl_eps(pot_big, 3, 6)
        fill_Akl!(Akl, ε_arr, pot_big, 3, 6)
        fill_Akl!(Akl, ε_arr, pot, 1, 4)
        Akl1, ε1 = initialize_Akl_eps(pot, 1, 4)
        fill_Akl!(Akl1, ε1, pot, 1, 4)
        rows, cols = size(Akl1)
        @test Akl[1:rows, 1:cols] == Akl1
        @test ε_arr[1:cols] == ε1
        @test all(iszero, Akl[rows+1:end, :]) && all(iszero, Akl[:, cols+1:end])
        @test all(iszero, ε_arr[cols+1:end])

        # Invalid buffers throw before any write (issues #19, #44).
        Akl, ε_arr = initialize_Akl_eps(pot, 1, 4)
        Akl .= 7.0
        ε_arr .= 7.0
        Akl_copy, ε_copy = copy(Akl), copy(ε_arr)
        rows, cols = size(Akl)
        @test_throws DimensionMismatch fill_Akl!(Akl[1:rows-1, :], ε_arr, pot, 1, 4)
        @test_throws DimensionMismatch fill_Akl!(Akl[:, 1:cols-1], ε_arr, pot, 1, 4)
        @test_throws DimensionMismatch fill_Akl!(Akl, ε_arr[1:cols-1], pot, 1, 4)
        @test_throws ArgumentError fill_Akl!(Akl, ε_arr, pot, -1, 4)
        @test_throws ArgumentError fill_Akl!(Akl, ε_arr, pot, 1, -2)
        @test_throws ArgumentError fill_Akl!(Akl, view(Akl, 1, :), pot, 1, 4)
        @test_throws ArgumentError fill_Akl!(Akl, pot.vcoeffs, pot, 1, 2)
        @test_throws ArgumentError fill_Akl!(Akl, Float32.(ε_arr), pot, 1, 4)
        @test_throws ArgumentError fill_Akl!(Float32.(Akl), ε_arr, pot, 1, 4)
        @test_throws ArgumentError fill_Akl!(Akl, ε_arr, Potential([1//2, 0//1, 1//1]), 1, 4)
        A3 = fill(7.0, size(Akl)..., 2)
        @test_throws MethodError fill_Akl!(A3, ε_arr, pot, 1, 4)
        @test all(==(7.0), A3)
        @test Akl == Akl_copy
        @test ε_arr == ε_copy
    end

    @testset "Aqua quality assurance" begin
        Aqua.test_all(BenderWu)
    end

    # Nested testsets share this scope: assigning `pot` inside one rebinds the fixture.
    @test pot.vcoeffs == [0.5, 0.0, 1.0] && eltype(pot.vcoeffs) == Float64

end
