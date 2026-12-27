module BenderWu

# Bender-Wu method for perturbative energy levels of polynomial potentials
# Reference: arXiv:1608.08256

export Potential, clear_cache!
export max_k, A_kl, ε_l
export initialize_Akl_eps, fill_Akl!, eigenstate_coeffs, energy_coeffs
export find_epoly, energy_polynomials, epoly_taylor_derivatives, evaluate_epoly

"""
    Potential(vcoeffs)
    Potential(pairs)

Represents a polynomial potential with coefficients `vcoeffs`, where `vcoeffs[n]`
is the coefficient of x^(n+1). The index-to-power map is therefore offset by one:

| index     | `vcoeffs[1]` | `vcoeffs[2]` | `vcoeffs[3]` | … | `vcoeffs[n]` |
|-----------|--------------|--------------|--------------|---|--------------|
| power     | x²           | x³           | x⁴           | … | x^(n+1)      |

A second constructor accepts `power => coefficient` pairs for cases where the
positional convention is awkward — e.g. potentials with widely separated terms.
`Potential([2 => 0.5, 4 => 1.0])` is equivalent to `Potential([0.5, 0.0, 1.0])`.
Powers must be ≥ 2; duplicate powers are summed.

Coefficients must be real and finite, and ω = √(2·vcoeffs[1]) must be finite.
For rational coefficients, 2·vcoeffs[1] must be the square of a rational, so
that ω is exact; otherwise use `BigFloat`.
The element type must be concrete: abstract eltypes such as `Real[…]` or
`Rational[…]` throw an `ArgumentError`. It is normalized on construction:

- `Integer` coefficients are promoted to `float(T)` (`Int` → `Float64`,
  `BigInt` → `BigFloat`).
- `Rational{Int64}` (and any `Rational{<:Base.BitInteger}`) coefficients are
  promoted to `Rational{BigInt}` to prevent integer overflow at higher
  perturbation orders.
- Other real types (`Float64`, `BigFloat`, `Rational{BigInt}`, …) are kept.

The constructor copies `vcoeffs`, so later changes to the caller's vector do
not affect the potential. Treat `pot.vcoeffs` as read-only: `ω` and the
support data are derived from it on construction. Construct a new `Potential`
for a different polynomial.

A `BigFloat` potential is bound to the precision and rounding mode active when
it was constructed: `ω` and all computations use that context. Calling `A_kl`,
`ε_l`, `fill_Akl!` or `find_epoly` under a different `precision(BigFloat)` or
`rounding(BigFloat)` throws an `ArgumentError`. To get more digits, construct a
new `Potential` inside `setprecision(n) do … end`.
Start from exact values: `BigFloat(0.1)` carries the rounding error of the
`Float64` literal, while `BigFloat(1//10)` is correct at the working precision.

Fields prefixed with an underscore are internal implementation details.

A `Potential` holds no mutable state, so it may be shared across threads.
On Julia 1.10, `setprecision` and `setrounding` blocks change the `BigFloat`
context of every task. Avoid them while other tasks query `BigFloat`
potentials: a query that starts inside such a block throws, and one already
running can silently continue at the new precision. Recent versions such as
1.13 keep these blocks local to their task.

# Example
```julia
pot   = Potential([0.5, 0.0, 1.0])        # Float64, V(x) = 0.5x² + x⁴
pot   = Potential([2 => 0.5, 4 => 1.0])   # same potential via power => coeff pairs
pot_r = Potential([1//2, 0//1, 1//1])     # Rational — auto-promoted to Rational{BigInt}
epoly = find_epoly(pot, 2)
```
"""
struct Potential{T}
    vcoeffs::Vector{T}
    ω::T
    _active_orders::Vector{Int}
    _context::Union{Nothing, Tuple{Int, RoundingMode}}
end

function Potential(vcoeffs::AbstractVector{T}) where T
    # The algorithm's domain is real-valued coefficients (ω = √(2·vcoeffs[1])
    # must be real). Catch non-real eltypes here so callers get a clear error
    # rather than a downstream MethodError from `>` on Complex/etc.
    T <: Real || throw(ArgumentError(
        "Potential supports real-valued coefficient types only " *
        "(Float64, BigFloat, Rational); got eltype = $T"))
    # Normalization and BigFloat context binding dispatch on the element type,
    # so an abstract eltype (e.g. `Real[...]`) would bypass both.
    isconcretetype(T) || throw(ArgumentError(
        "vcoeffs must have a concrete element type; got eltype = $T. " *
        "Convert first, e.g. float.(v) or Rational{BigInt}.(v)"))
    isempty(vcoeffs) && throw(ArgumentError("vcoeffs must be non-empty"))
    # Always copy, so the potential owns its coefficients and caller-side
    # mutation cannot desynchronize them from ω.
    S = _coeff_type(T)
    vc = collect(S, vcoeffs)
    # Catches Inf, NaN, and zero-denominator rationals such as 1//0.
    all(isfinite, vc) || throw(ArgumentError(
        "vcoeffs must be finite; got $vc"))
    # Bender-Wu requires a positive harmonic baseline ω = √(2·vcoeffs[1]).
    # vcoeffs[1] ≤ 0 either makes ω complex (negative) or zero (which would
    # cause division-by-zero in the recurrence).
    vc[1] > zero(S) || throw(ArgumentError(
        "vcoeffs[1] (coefficient of x²) must be strictly positive; got $(vc[1])"))
    ω = _compute_ω(vc[1])
    isfinite(ω) || throw(ArgumentError(
        "ω = √(2·vcoeffs[1]) is not finite: 2·vcoeffs[1] overflows $S " *
        "for vcoeffs[1] = $(vc[1])"))
    active_orders = findall(!iszero, @view vc[2:end])
    Potential(vc, ω, active_orders, _numeric_context(S))
end

# Element type a Potential stores for input eltype T. Integers become floats
# (ω is generally irrational); fixed-width rationals become Rational{BigInt}
# to prevent integer overflow at higher perturbation orders.
_coeff_type(::Type{T}) where {T} = T
_coeff_type(::Type{T}) where {T<:Integer} = float(T)
_coeff_type(::Type{Rational{T}}) where {T<:Base.BitInteger} = Rational{BigInt}

function Potential(pairs::AbstractVector{<:Pair{<:Integer,T}}) where T
    isempty(pairs) && throw(ArgumentError("pairs must be non-empty"))
    any(first(p) < 2 for p in pairs) &&
        throw(ArgumentError("powers must be ≥ 2 (no x⁰ or x¹ terms allowed)"))
    maxp = maximum(first, pairs)
    # Accumulate in the normalized type so duplicate powers can't overflow
    # (e.g. Rational{Int} sums happen in Rational{BigInt}).
    vc = zeros(_coeff_type(T), maxp - 1)
    for (p, c) in pairs
        vc[p - 1] += c
    end
    return Potential(vc)
end

# Print a concise summary with only the coefficients; the other fields derive from them.
Base.show(io::IO, pot::Potential) = print(io, "Potential(", pot.vcoeffs, ")")

"""
    clear_cache!(pot)

Deprecated no-op that returns `pot`. Potentials hold no caches since v1.3.
"""
function clear_cache!(pot::Potential)
    Base.depwarn("clear_cache! is deprecated and does nothing: potentials no longer cache results.", :clear_cache!)
    return pot
end

# Domain checks for public queries: quantum numbers ν and orders l are nonnegative.
function _check_level(ν::Int)
    ν < 0 && throw(ArgumentError("quantum number ν must be non-negative, got $ν"))
    return nothing
end
function _check_order(l::Int)
    l < 0 && throw(ArgumentError("perturbation order must be non-negative, got $l"))
    return nothing
end

"""
    max_k(pot, ν, l)

Return an upper bound K_l^(ν) on the k-index at perturbation order `l` for quantum number `ν`.

K_l^(ν) bounds the support of the wave function coefficients A_{k,l}^(ν): all
coefficients with k > K_l^(ν) vanish. The coefficient at k = K_l^(ν) can vanish
too, for example when no order `l` can be formed from the terms of `pot`. The
bound depends on the degree of the leading perturbation term in `pot`. Throws `ArgumentError` for negative `ν` or `l`.
"""
function max_k(pot::Potential, ν::Int, l::Int)
    _check_level(ν)
    _check_order(l)
    return _max_k(pot, ν, l)
end

function _max_k(pot::Potential, ν::Int, l::Int)
    active_orders = pot._active_orders
    # Pure harmonic oscillator: no perturbation terms, all higher-order
    # corrections vanish, so Kl = ν for l=0 and 0 otherwise.
    isempty(active_orders) && return iszero(l) ? ν : 0
    L = first(active_orders)
    l < L ? (iszero(l) ? ν : 0) : ν + (L + 2) * (l ÷ L) + l % L
end

# Wave-function degree relative to ν. Each perturbation x^(n+2) at order n
# raises the bound by n+2. The energy convolution keeps the degree of an
# earlier column, which is covered by that bound since its energy order is
# itself reachable. A negative degree marks an unreachable order.
function _relative_degrees(pot, order)
    degrees = fill(-1, order+1)
    degrees[1] = 0
    for l in 1:order
        for n in pot._active_orders
            n > l && break
            previous = degrees[l-n+1]
            previous < 0 && continue
            degrees[l+1] = max(degrees[l+1], previous+n+2)
        end
    end
    return degrees
end

function _compute_ω(v::Rational{T}) where T
    two_v = 2 * v
    n, d = numerator(two_v), denominator(two_v)
    sn, sd = isqrt(n), isqrt(d)
    sn^2 == n && sd^2 == d ||
        throw(ArgumentError("2·vcoeffs[1] = $two_v is not a perfect rational square; ω is irrational"))
    return Rational{T}(sn, sd)
end
_compute_ω(v) = sqrt(2 * v)

# Numeric context a Potential is bound to: BigFloat results depend on the
# global precision and rounding mode; other supported types have none.
_numeric_context(::Type) = nothing
_numeric_context(::Type{BigFloat}) = (precision(BigFloat), rounding(BigFloat))

# Throw if `pot` is used under a different numeric context than it was
# constructed in, so ω and new arithmetic never mix precisions.
function _check_context(pot::Potential{T}) where T
    ctx = _numeric_context(T)
    ctx == pot._context && return nothing
    throw(ArgumentError(
        "Potential{$T} was constructed with (precision, rounding) = " *
        "$(pot._context) but is used with $ctx. Construct a new Potential " *
        "under the target precision, ideally from exact inputs."))
end

# Energy correction ε_l from the recurrence at k = ν, where A(ν, l) = 0 for l > 0.
@inline function _eps_update(Akl, pot::Potential, ν::Int, l::Int)
    ε = -(ν+2) * (ν+1) ÷ 2 * Akl[ν+3, l+1]
    for n in pot._active_orders
        n > min(l, ν-2) && break
        ε += pot.vcoeffs[n+1] * Akl[ν-n-1, l-n+1]
    end
    return ε
end

"""
    A_kl(pot, ν, k, l)

Return the wave function expansion coefficient A_{k,l}^(ν).

The ν-th perturbed eigenstate is expanded as ψ_ν(x) = e^{-ω x² / 2}·∑_l g^l ∑_k
A_{k,l}^(ν) · x^k, so A_{k,l}^(ν) is the coefficient of the monomial x^k at
perturbation order `l` (see [`eigenstate_coeffs`](@ref) for the full table).
Each call solves the recurrence through order `l`; to read many coefficients,
call [`eigenstate_coeffs`](@ref) once.

Throws `ArgumentError` for negative `ν`. Negative `k` and `l` are valid
boundary arguments of the recurrence.

Boundary conditions:
- Returns `zero` for k < 0, l < 0, or k > K_l^(ν)
- Returns `one` for k == ν, l == 0 (normalisation)
- Returns `zero` for k == ν, l > 0 (higher orders do not change the x^ν coefficient)
"""
function A_kl(pot::Potential{T}, ν::Int, k::Int, l::Int) where T
    _check_context(pot)
    _check_level(ν)
    # Answer structural zeros and the normalisation without solving.
    (k < 0 || l < 0 || isodd(k+l+ν)) && return zero(T)
    k == ν && return iszero(l) ? one(T) : zero(T)
    bound = last(_relative_degrees(pot, l))
    (bound < 0 || k - ν > bound) && return zero(T)
    return eigenstate_coeffs(pot, ν, l)[k+1, l+1]
end

"""
    ε_l(pot, ν, l)

Return the perturbative energy correction ε_l^(ν) for quantum number `ν` at
perturbation order `l`.

Odd orders vanish identically. Order l=0 returns the unperturbed harmonic
energy ω·(ν + 1/2), where ω = √(2·vcoeffs[1]). Each call solves the
recurrence through order `l`. Throws `ArgumentError` for negative `ν` or `l`.
Couplings too far apart in strength for the element type are handled as in
[`energy_coeffs`](@ref).

# `l` is the BW recursion index, not the physical perturbation order

`ε_l` is the coefficient of `g^l` in E_ν(g) for the scaled Hamiltonian
H(g) = -½∂ₓ² + V(gx)/g², where V is the polynomial from `vcoeffs`. A monomial
`c·x^p` enters H(g) as `c·g^(p-2)·x^p`. Odd orders vanish for every potential
because g → −g together with x → −x leaves H(g) unchanged.

With a single anharmonic monomial `x^p`, set `L = p − 2`. The physical coupling
is `λ = g^L`, the k-th order in λ sits at `l = k·L`, and `ε_l = 0` unless `L`
divides `l`. For a sextic, `ε_l(pot, ν, 2) = 0` and the first nonzero
correction is at `l = 4`.

With several anharmonic monomials, a nonzero `ε_l` needs `l` to be a sum of
active indices `p − 2`, repeats allowed. In particular, the gcd of the active
indices must divide `l`. That condition is necessary but not sufficient, and
the first nonzero index alone does not decide which orders vanish. For
V = x²/2 + x⁶ + x⁸ (indices 4 and 6) the x⁸ term contributes at `l = 6`:

```julia
pot = Potential([1//2, 0//1, 0//1, 0//1, 1//1, 0//1, 1//1])
ε_l(pot, 0, 6)   # → 105//16
```

See the "Conventions" section of the README for worked examples. To get many
orders at fixed ν, call [`energy_coeffs`](@ref) once rather than `ε_l` per order.
"""
function ε_l(pot::Potential{T}, ν::Int, l::Int) where T
    _check_context(pot)
    _check_level(ν)
    _check_order(l)
    iszero(l) && return pot.ω * (ν + one(T)/2)
    (isodd(l) || last(_relative_degrees(pot, l)) < 0) && return zero(T)
    ε, in_bigfloat = _energies(pot, _energy_plan(pot, ν, l), ν, l:l)
    in_bigfloat && _warn_bigfloat(T)
    return only(ε)
end

# Minimum buffer size `(rows, cols)` for the iterative solver at quantum number
# `ν` up to order `l`: `Akl` needs at least `rows × cols` and `ε` at least `cols`
# entries. `max_k` is nondecreasing in `l` once floored at ν, so the size at the
# highest order covers every lower one. Throws `ArgumentError` for negative `ν`
# or `l`.
function _buffer_size(pot::Potential, ν::Int, l::Int)
    _check_level(ν)
    _check_order(l)
    # max(ν, …): pure harmonic potentials have max_k = 0 for l > 0, but the
    # boundary condition still writes Akl[ν+1, 1].
    # +3: one for the 1-based offset, two for the A(k+2, l) read at k = K_l.
    return max(ν, _max_k(pot, ν, l)) + 3, l + 1
end

"""
    initialize_Akl_eps(pot, ν, l)

Allocate and return zero-initialised arrays `(Akl, ε)` sized for the iterative
computation up to perturbation order `l` for quantum number `ν`.

`Akl` has dimensions `(max(ν, K_l^(ν)) + 3) × (l + 1)` and `ε` has length
`l + 1`. Element type matches `eltype(pot.vcoeffs)`. Pass these arrays to
`fill_Akl!`; any arrays at least this large work too. Throws `ArgumentError`
for negative `ν` or `l`.
"""
function initialize_Akl_eps(pot::Potential, ν::Int, l::Int)
    rows, cols = _buffer_size(pot, ν, l)
    T = eltype(pot.vcoeffs)
    return zeros(T, rows, cols), zeros(T, cols)
end

"""
    fill_Akl!(Akl, ε, pot, ν, maxorder)

Fill pre-allocated arrays `Akl` and `ε` in-place with wave function coefficients
and energy corrections up to perturbation order `maxorder` for quantum number `ν`.

In floating point, each order `l` of `Akl` is computed in three steps:

1. Compute `Akl[k, l]` for k > ν (descending from K_l^(ν))
2. Compute `ε[l]` from the boundary condition at k = ν
3. Compute `Akl[k, l]` for k < ν (descending from ν−1)

`ε` is then overwritten with the more accurate result of [`energy_coeffs`](@ref).
The entries of `Akl` overflow at high levels. For rational potentials, the
energies come from `energy_coeffs` first, and each order of `Akl` is then filled
from the highest k down in integer arithmetic.

Use `initialize_Akl_eps` to allocate arrays of the correct size. Buffers may
be reused across levels, potentials and orders as long as they are at least as
large as what `initialize_Akl_eps(pot, ν, maxorder)` allocates: both arrays are
zeroed before filling, so the result matches a fresh allocation exactly.
`Akl` must be a matrix and `ε` a vector, both with one-based indexing. Both
must have element type `eltype(pot.vcoeffs)` and must not share storage with
each other (e.g. `ε = view(Akl, 1, :)`) or with `pot.vcoeffs`.

Throws `ArgumentError` for negative `ν` or `maxorder`, non-one-based axes, a
mismatched element type, overlapping buffers or couplings too far apart (see
[`energy_coeffs`](@ref)), and `DimensionMismatch` for undersized buffers, all
before writing anything.

Cells that vanish identically are skipped and left zero:

- parity: A_{k,l} = 0 unless k + l + ν is even, and ε_l = 0 for odd l;
- support: an order l can only occur if it is a sum of active perturbation
  indices n (`vcoeffs[n+1] ≠ 0`). Its wave-function degree is bounded by the
  largest sum of their powers n+2, plus ν. A pure harmonic potential only
  has l = 0.

# Note
Array indexing is 1-based: `Akl[k+1, l+1]` holds the coefficient for index k
at order l, and `ε[l+1]` holds the energy correction at order l.
"""
function fill_Akl!(Akl::AbstractMatrix, ε::AbstractVector, pot::Potential, ν::Int, maxorder::Int)
    _check_context(pot)
    # The solver indexes Akl[k+1, l+1] and ε[n+1].
    Base.require_one_based_indexing(Akl, ε)
    T = eltype(pot.vcoeffs)
    rows, cols = _buffer_size(pot, ν, maxorder)
    (size(Akl, 1) < rows || size(Akl, 2) < cols) &&
        throw(DimensionMismatch("Akl must be at least $rows×$cols, got $(join(size(Akl), '×'))"))
    length(ε) < cols &&
        throw(DimensionMismatch("ε must have length at least $cols, got $(length(ε))"))
    (eltype(Akl) === T && eltype(ε) === T) ||
        throw(ArgumentError("Akl and ε must have element type $T, got $(eltype(Akl)) and $(eltype(ε))"))
    # The recurrence reads ε while writing Akl (and vice versa), so shared
    # storage would silently corrupt its inputs.
    Base.mightalias(Akl, ε) &&
        throw(ArgumentError("Akl and ε must not share storage"))
    (Base.mightalias(Akl, pot.vcoeffs) || Base.mightalias(ε, pot.vcoeffs)) &&
        throw(ArgumentError("Akl and ε must not share storage with the potential's coefficients"))

    plan = _iterative_plan(_relative_degrees(pot, maxorder))
    if T <: Rational
        _fill_Akl!(Akl, ε, pot, ν, plan)
    else
        # The ε of the wave-function recurrence cancels badly in floating point
        # at high ν. Return the energies from the moments, which can throw for
        # BigFloat and therefore come first.
        energies = energy_coeffs(pot, ν, maxorder)
        _fill_Akl!(Akl, ε, pot, ν, plan)
        copyto!(ε, energies)
    end
    return nothing
end

# Precomputed loop bounds for `_fill_Akl!`, from the degrees of `_relative_degrees`.
function _iterative_plan(degrees)
    energy_orders = [l for l in 2:2:length(degrees)-1 if degrees[l+1] >= 0]
    # First order whose degree bound reaches each k-ν. Later bounds can
    # decrease for sparse potentials, so the kernel also checks each column.
    first_order = zeros(Int, maximum(degrees)+1)
    largest = 0
    for l in 1:length(degrees)-1
        bound = degrees[l+1]
        if bound > largest
            first_order[largest+2:bound+1] .= l
            largest = bound
        end
    end
    return (; degrees, energy_orders, first_order)
end

# A(k, l) from the recurrence
#   ω(k-ν)·A(k, l) = (k+2)(k+1)/2·A(k+2, l) + Σₙ ε_n·A(k, l-n) - Σₙ v_n·A(k-n-2, l-n),
# with v_n = vcoeffs[n+1]; `denominator` is ω(k-ν). Reads only entries the
# solver has already written or zeroed.
@inline function _iterative_A_kl(Akl, ε, pot, plan, denominator, ν, k, l)
    value = (k+2) * (k+1) ÷ 2 * Akl[k+3, l+1]
    limit = k > ν ? l - plan.first_order[k-ν+1] : l
    for n in plan.energy_orders
        n > limit && break
        bound = plan.degrees[l-n+1]
        (bound < 0 || k-ν > bound) && continue
        value += ε[n+1] * Akl[k+1, l-n+1]
    end
    for n in pot._active_orders
        n > min(l, k-2) && break
        value -= pot.vcoeffs[n+1] * Akl[k-n-1, l-n+1]
    end
    return value / denominator
end

function _fill_Akl!(Akl, ε, pot::Potential{T}, ν, plan) where T
    # The recurrence reads entries it never writes (padding rows, the k = ν row
    # for l > 0, entries beyond each order's support) and expects them zero.
    fill!(Akl, zero(T))
    fill!(ε, zero(T))
    ω = pot.ω
    Akl[ν+1, 1] = one(ω)
    ε[1] = ω * (ν + one(T)/2)
    denominators = [ω * delta for delta in -ν:length(plan.first_order)-1]
    for l in 0:length(plan.degrees)-1
        bound = plan.degrees[l+1]
        bound < 0 && continue
        kmax = ν + bound
        # Parity: only k with k + l + ν even are nonzero.
        if l > 0
            for k = kmax - isodd(kmax + l + ν):-2:ν+1
                Akl[k+1, l+1] =
                    _iterative_A_kl(Akl, ε, pot, plan, denominators[k+1], ν, k, l)
            end
            iseven(l) && (ε[l+1] = _eps_update(Akl, pot, ν, l))
        end
        for k = ν - 1 - iseven(l):-2:0
            Akl[k+1, l+1] =
                _iterative_A_kl(Akl, ε, pot, plan, denominators[k+1], ν, k, l)
        end
    end
    nothing
end

# Rational potentials: the same recurrence on integers. Column l is stored as
# numerators over one common denominator, A(k, l) = columns[l+1][k+1] / dens[l+1],
# so a cell is a sum of integer products and needs one gcd, with the numerator of
# ω(k-ν). Reduced fractions would need several gcds per product.
function _fill_Akl!(Akl, ε, pot::Potential{Rational{BigInt}}, ν, plan)
    fill!(Akl, zero(eltype(Akl)))
    fill!(ε, zero(eltype(ε)))
    maxorder = length(plan.degrees) - 1
    copyto!(ε, energy_coeffs(pot, ν, maxorder))
    ω, v, degrees = pot.ω, pot.vcoeffs, plan.degrees
    columns = [BigInt[] for _ in 0:maxorder]
    dens = [big(1) for _ in 0:maxorder]
    for l in 0:maxorder
        degrees[l+1] < 0 && continue
        kmax = ν + degrees[l+1]
        x = [BigInt() for _ in 0:kmax+2]            # +2: the read at k+2
        iszero(l) && (x[ν+1] = big(1))
        # Earlier columns that enter, as (shift in k, order, factor).
        sources = [(0, l-n, ε[n+1]) for n in 2:2:l if !iszero(ε[n+1]) && degrees[l-n+1] >= 0]
        append!(sources, [(n+2, l-n, -v[n+1]) for n in pot._active_orders if n <= l && degrees[l-n+1] >= 0])
        den = foldl(lcm, (c.den * dens[j+1] for (_, j, c) in sources); init=big(1))
        factors = [c.num * div(den, c.den * dens[j+1]) for (_, j, c) in sources]
        growth = Tuple{Int,BigInt}[]                # (k, r): cell k enlarged den by r
        # Parity: only k with k + l + ν even are nonzero, and kmax is one of
        # them. Order 0 starts below ν.
        for k in (iszero(l) ? ν-2 : kmax):-2:0
            k == ν && continue
            y = _muladd!(BigInt(), x[k+3], big(widemul(k+2, k+1) ÷ 2))
            for (i, (shift, j, _)) in enumerate(sources)
                0 <= k - shift <= ν + degrees[j+1] || continue
                _muladd!(y, factors[i], columns[j+1][k-shift+1])
            end
            iszero(y) && continue
            # Divide by ω(k-ν). What does not divide y moves into the common
            # denominator. The next cell reads only x[k+1] of this column, so the
            # cells above can wait for the rescaling below.
            _mul!(y, ω.den)
            d = ω.num * (k - ν)
            g = copysign(gcd(y, d), d)
            x[k+1] = div(y, g)
            r = div(d, g)
            isone(r) && continue
            den *= r
            push!(growth, (k, r))
            foreach(c -> _mul!(c, r), factors)
        end
        # Bring every cell to the final denominator: multiply by the r of all lower k.
        scale = big(1)
        for k in 0:kmax
            _mul!(x[k+1], scale)
            !isempty(growth) && k == last(growth)[1] && _mul!(scale, pop!(growth)[2])
        end
        g = den
        for y in x
            isone(g) && break
            g = gcd(g, y)
        end
        dens[l+1] = div(den, g)
        columns[l+1] = isone(g) ? x : [div(y, g) for y in x]
        for k in 0:kmax
            y = columns[l+1][k+1]
            iszero(y) || (Akl[k+1, l+1] = y // dens[l+1])
        end
    end
    return nothing
end

"""
    eigenstate_coeffs(pot, ν, l)

Return the 2D array of wave function expansion coefficients A_{k,l}^(ν) up to
BW recursion order `l` for quantum number `ν`.

The ν-th perturbed eigenstate is expanded as ψ_ν(x) = e^{-ω x² / 2}·∑_l g^l ∑_k
A_{k,l}^(ν) · x^k (g is the coupling of H(g), see [`ε_l`](@ref)). This function
returns the full coefficient table A_{k,l}^(ν), packed into a single 2D array
indexed as `Akl[k+1, l+1]`
(1-based offset matches [`fill_Akl!`](@ref)). The k=ν entry of the zeroth-order
column is fixed by normalisation (`Akl[ν+1, 1] == one(T)`); other entries in
that column encode the Hermite-like polynomial of the unperturbed eigenstate
and are generally non-zero for ν ≥ 2.

It allocates its own buffers and runs the same solver as [`fill_Akl!`](@ref),
for callers who want only the eigenstate coefficients and not the
energy-correction array. Element type matches `eltype(pot.vcoeffs)`.

# `l` is the BW recursion index
See the [`ε_l`](@ref) docstring for the relation between `l` and the physical
perturbation order (single-monomial case: `l = k·L`).

# Example
```julia
pot = Potential([0.5, 0.0, 1.0])      # V = x²/2 + x⁴
Akl = eigenstate_coeffs(pot, 0, 4)    # ground state, up to BW order 4
Akl[1, 1] == 1.0                       # unperturbed ground state coefficient
```
"""
function eigenstate_coeffs(pot::Potential, ν::Int, l::Int)
    rows, cols = _buffer_size(pot, ν, l)
    _check_context(pot)
    # Uninitialised, because `_fill_Akl!` clears the buffers before reading.
    T = eltype(pot.vcoeffs)
    Akl, ε = Matrix{T}(undef, rows, cols), Vector{T}(undef, cols)
    _fill_Akl!(Akl, ε, pot, ν, _iterative_plan(_relative_degrees(pot, l)))
    return Akl
end

# Energies without wave functions. The hypervirial theorem relates the moments
# ⟨x^p⟩_l (the coefficient of g^l in ⟨x^p⟩) of one level to each other, and the
# Hellmann-Feynman theorem gives ε_l from them. In the scaled variables
#   ⟨x^p⟩_l = s^p λ^(-l) M(p, l),   ε_l = 2ω²s² λ^(-l) e_l,
# with w_n = v_n (λs)^n / (2ω²), v_n = vcoeffs[n+1] and q = 1/(4ω²s⁴), they read
#   (m+1)·M(m+1, l) = 4m Σ_j e_j·M(m-1, l-j) + q·m(m-1)(m-2)·M(m-3, l)
#                     - 2 Σ_n (2m+n+2)·w_n·M(m+n+1, l-n),
#   l·e_l = Σ_n n·w_n·M(n+2, l-n),   M(0, l) = δ_{l0}.
# The level ν enters only through e_0 = (ν+1/2)/(2ωs²).
# docs/moment-energies.md has the derivation and the choice of the scales.
struct _EnergyPlan{S,F,G}
    N::Int
    active::Vector{Int}     # perturbation indices that enter, see _active_up_to
    reachable::BitVector    # reachable[l+1]: l is a sum of active indices
    w::Vector{S}            # w_n for n in active
    q::S
    level::F                # ν ↦ 4e_0
    unscale::G              # (e_l, l) ↦ ε_l
end

function _EnergyPlan(pot::Potential, N::Int, active, w, q, level, unscale)
    reachable = BitVector(d >= 0 for d in _relative_degrees(pot, N))
    return _EnergyPlan(N, active, reachable, w, q, level, unscale)
end

# Perturbation indices that can enter ε_l for even l ≤ N. Odd ones only enter in
# pairs, so n also needs the smallest odd index as a partner within N.
function _active_up_to(pot, N)
    odd = filter(isodd, pot._active_orders)
    partner = isempty(odd) ? 0 : first(odd)
    return filter(n -> n + isodd(n) * partner <= N, pot._active_orders)
end

"""
    _energy_plan(pot, ν, N)

Scales and couplings of the moment recurrence for orders up to `N` and levels up
to `ν`, for a potential with at least one perturbation index ≤ `N`. The generic
method leaves the recurrence unscaled (s = λ = 1).
"""
function _energy_plan(pot::Potential{T}, ν::Int, N::Int) where T
    ω, v = pot.ω, pot.vcoeffs
    active = _active_up_to(pot, N)
    U = 4 * v[1]            # 2ω²
    w = T[v[n+1] / U for n in active]
    return _EnergyPlan(pot, N, active, w, 1 / (2U), ν -> 2ω * (2T(ν) + one(T)) / U, (e, l) -> U * e)
end

# Rational potentials: s² = 1/(2ω) and λ = C·(2ω)^(3/2) make q = 1 and every w_n,
# M(p, l) and e_l an integer, so the kernel runs on BigInt and its divisions are
# exact. (e_0 is a half-integer, but only 4e_0 enters.)
function _energy_plan(pot::Potential{Rational{BigInt}}, ν::Int, N::Int)
    ω, v = pot.ω, pot.vcoeffs
    active = _active_up_to(pot, N)
    t = 2ω
    D = foldl(lcm, (denominator(v[n+1]) for n in active); init=big(1))
    C = t == 2 ? D : D * numerator(t) * denominator(t)
    w = BigInt[2 * v[n+1] * C^n * t^(n-2) for n in active]
    step = C^2 * t^3
    return _EnergyPlan(pot, N, active, w, big(1), ν -> 2 * (2big(ν) + 1), (e, l) -> ω * e / step^(l÷2))
end

# Floats: s² and λs are powers of two, so scaling adds no rounding error unless a
# value leaves the normal range. s² is about (N+2ν)/(2ω), because unscaled
# moments grow like ((N+ν)/ω)^(p/2) and overflow long before ε_l does. λs is as
# large as |w_n| ≤ 1 allows for every n, so that weak couplings do not underflow.
# `spread` replaces N+2+2ν in s².
# Types narrower than Float64 have too little range and are computed in Float64.
_work_type(::Type{T}) where T = T
_work_type(::Type{<:Union{Float16,Float32}}) = Float64
function _energy_plan(pot::Potential{T}, ν::Int, N::Int; spread=N + 2 + 2.0ν) where T<:AbstractFloat
    S = _work_type(T)
    ω, v = S(pot.ω), S.(pot.vcoeffs)
    active = _active_up_to(pot, N)
    a = exponent(v[1]) + 1
    c = ldexp(v[1], 1 - a)                                          # ω² = c·2^a
    h = exponent(spread) - exponent(ω) - 1                          # log2 of s²
    μ = minimum(fld(a - exponent(v[n+1]) - 1, n) for n in active)   # log2 of λs
    w = S[ldexp(v[n+1], μ*n - a - 1) / c for n in active]
    level(ν) = (S(ν) + one(S)/2) * (2 * ldexp(ω, -a - h) / c)
    unscale(e, l) = T(ldexp(2c * e, a + h - μ*l + h*(l÷2)))
    return _EnergyPlan(pot, N, active, w, ldexp(1 / c, -a - 2h - 2), level, unscale)
end

# In-place BigInt operations; the kernel spends its time here. `_accumulator`
# returns a fresh BigInt, so computed entries of M and e never share storage.
_accumulator(::Type{T}) where T = zero(T)
_accumulator(::Type{BigInt}) = BigInt()
_muladd!(s, a, b) = muladd(a, b, s)
function _muladd!(s::BigInt, a::BigInt, b::BigInt)
    ccall((:__gmpz_addmul, Base.GMP.libgmp), Cvoid, (Ref{BigInt}, Ref{BigInt}, Ref{BigInt}), s, a, b)
    return s
end
_mul!(s, a) = s * a
_mul!(s::BigInt, a::BigInt) = Base.GMP.MPZ.mul!(s, a)
_divexact!(s, d::Int) = s / d
function _divexact!(s::BigInt, d::Int)
    r = ccall((:__gmpz_tdiv_q_ui, Base.GMP.libgmp), Culong, (Ref{BigInt}, Ref{BigInt}, Culong), s, s, d)
    iszero(r) || error("internal: inexact division in the moment recurrence")
    return s
end

# e_l for l = 0:N in entry l+1, from the recurrences above. Entry 1 stays zero.
# ε_N needs only the moments with p + l ≤ N + 2, and those need no others.
# M(p, l) vanishes unless p + l is even and l is reachable.
function _scaled_energies(plan::_EnergyPlan{S}, ν::Int) where S
    (; N, active, reachable, w, q) = plan
    e = fill(zero(S), N+1)
    M = fill(zero(S), N+1, N+3)     # M[l+1, p+1]
    M[1, 1] = one(S)
    energy_orders = [l for l in 2:2:N if reachable[l+1]]
    # Coefficients at m = 1:N+1. Multiplying by q first keeps m(m-1)(m-2) from
    # overflowing, both in Int and in Float16.
    e0 = plan.level(ν)
    conv = [S(4m) for m in 1:N+1]
    diag = [m * e0 for m in 1:N+1]
    kinetic = [q * m * (m-1) * (m-2) for m in 1:N+1]
    source = [-2 * (2m + n + 2) * w[i] for (i, n) in enumerate(active), m in 0:N+1]
    force = [n * w[i] for (i, n) in enumerate(active)]
    for l in 0:N
        reachable[l+1] || continue
        if l > 0 && iseven(l)
            acc = _accumulator(S)
            for (i, n) in enumerate(active)
                n > l && break
                acc = _muladd!(acc, force[i], M[l-n+1, n+3])
            end
            e[l+1] = _divexact!(acc, l)
        end
        for m in (iseven(l) ? 1 : 0):2:N+1-l
            acc = _accumulator(S)
            if m > 0
                for j in energy_orders
                    j > l && break
                    acc = _muladd!(acc, e[j+1], M[l-j+1, m])
                end
                acc = _mul!(acc, conv[m])
                acc = _muladd!(acc, diag[m], M[l+1, m])
                m > 2 && (acc = _muladd!(acc, kinetic[m], M[l+1, m-2]))
            end
            for (i, n) in enumerate(active)
                n > l && break
                acc = _muladd!(acc, source[i, m+1], M[l-n+1, m+n+2])
            end
            M[l+1, m+2] = _divexact!(acc, m+1)
        end
    end
    return e
end

# Whether the scaled energy e_l, or a coefficient of its polynomial, may have lost
# digits to underflow. The strongest coupling sets λ, so this happens if ε_l needs
# much weaker ones. A subnormal value always counts. A zero can also be exact, and
# a value below √floatmin can be accurate or a sum of subnormal terms times large
# factors. These count if a product Π w_n^k_n, Σ n·k_n = l, can be below √floatmin,
# which leaves the other half of the exponent range to the moments. Some factor
# then has |w_n|^(l/n) < √floatmin. Only n for which l-n is reachable occur in such
# a product.
_underflows(plan, e, l) = false
function _underflows(plan::_EnergyPlan{S}, e, l) where S<:AbstractFloat
    abs(e) < sqrt(floatmin(S)) || return false
    return 0 < abs(e) < floatmin(S) || any(n <= l && plan.reachable[l-n+1] && abs(x)^(l/n) < sqrt(floatmin(S))
                                           for (x, n) in zip(plan.w, plan.active))
end

# ε_l at level ν for each l in `orders`, and whether any of them come from BigFloat,
# which takes over for those that underflow. Callers warn once with _warn_bigfloat.
function _energies(pot::Potential{T}, plan, ν::Int, orders) where T
    e = _scaled_energies(plan, ν)
    ε = T[plan.unscale(e[l+1], l) for l in orders]
    affected = findall(l -> _underflows(plan, e[l+1], l), orders)
    isempty(affected) && return ε, false
    bigpot = _bigfloat_potential(pot)
    ε[affected], _ = _energies(bigpot, _energy_plan(bigpot, ν, plan.N), ν, orders[affected])
    return ε, true
end

function _bigfloat_potential(pot::Potential{T}) where T
    T === BigFloat && throw(ArgumentError("the terms of the potential are too far apart in " *
                                          "strength for BigFloat; use Rational coefficients"))
    return Potential(BigFloat.(pot.vcoeffs))
end
_warn_bigfloat(T) = @warn "The terms of the potential are too far apart in strength for $T. " *
                          "Computing the affected energies in BigFloat and rounding back to $T."

"""
    energy_coeffs(pot, ν, maxorder)

Return the energy corrections ε_l^(ν) for l = 0, …, `maxorder` as a vector, with
ε_l in entry `l+1`, from a single solve. Entry `l+1` equals
[`ε_l`](@ref)`(pot, ν, l)`, and odd orders are zero. Element type matches
`eltype(pot.vcoeffs)`. Throws `ArgumentError` for negative `ν` or `maxorder`.

The solver uses recurrences for the moments ⟨x^p⟩ instead of the wave function,
so its cost hardly depends on `ν`. Rational potentials give exact results.

Floating-point results are far more accurate at high levels than energies from
the wave function. Digits are still lost where the contributions of different
couplings to ε_l cancel, and high orders overflow, the earlier the higher the
level. To check a result, repeat it in `BigFloat` or with rational coefficients.
`Float32` and `Float16` potentials are computed in `Float64` and rounded at the
end. If the terms of the potential differ so much in strength that an energy may
have lost digits to underflow, that energy is computed in `BigFloat` at its
current precision and rounded back, with a warning. A `BigFloat` potential throws
an `ArgumentError` instead, but its range is so large that this hardly occurs.

# Example
```julia
pot = Potential([1//2, 0//1, 1//1])   # V = x²/2 + x⁴
energy_coeffs(pot, 0, 4)              # Rational{BigInt}[1//2, 0, 3//4, 0, -21//8]
```
"""
function energy_coeffs(pot::Potential{T}, ν::Int, maxorder::Int) where T
    _check_level(ν)
    _check_order(maxorder)
    _check_context(pot)
    ε = zeros(T, maxorder+1)
    ε[1] = pot.ω * (ν + one(T)/2)
    N = maxorder - isodd(maxorder)      # odd orders vanish
    isempty(_active_up_to(pot, N)) && return ε
    plan = _energy_plan(pot, ν, N)
    orders = [l for l in 2:2:N if plan.reachable[l+1]]
    corrections, in_bigfloat = _energies(pot, plan, ν, orders)
    in_bigfloat && _warn_bigfloat(T)
    ε[orders .+ 1] = corrections
    return ε
end

"""
    find_epoly(pot, order; threaded=false)

Return the coefficients of the energy polynomial ε^(order)(ν) at perturbation
order `order`.

The energy polynomial at even order l has degree at most l/2+1 and parity
(-1)^(l/2+1) in ν+1/2.

- Rational potentials: the polynomial is interpolated in ν(ν+1) from exact
  energies at about half as many integer levels as there are coefficients. Pass
  `threaded=true` to sample levels concurrently, up to the number of Julia threads.
- Floating-point potentials: a single solve of the recurrence behind
  [`energy_coeffs`](@ref) gives the coefficients directly, so `threaded` has no
  effect. Like `energy_coeffs`, it may switch to `BigFloat` with a warning.

Returns a zero vector for odd orders and for even orders that cannot be
formed from the potential's active perturbation indices.
Throws `ArgumentError` for negative `order`.
The element type matches `eltype(pot.vcoeffs)`. For many orders, call
[`energy_polynomials`](@ref) once.

# Accuracy
`Rational` potentials are exact. Floating-point coefficients are about as
accurate as the energies: in `Float64`, the worst relative error at order 50 is
3e-16 for `V = x²/2 + x⁴` and 9e-15 for `V = x²/2 + x³ + x⁴`. Digits are lost
where the contributions of different couplings cancel, and high orders overflow.
To check a result, repeat it in `BigFloat` or with rational coefficients.

A `BigFloat` potential is bound to its construction precision and rounding
mode, at every `order`. After changing either, build a new `Potential` inside
the target context.

# Example
```julia
pot   = Potential([0.5, 0.0, 1.0])
epoly = find_epoly(pot, 2)          # first correction for quartic oscillator
evaluate_epoly(3, epoly)            # energy correction at ν = 3
```
"""
function find_epoly(pot::Potential{T}, order::Int; threaded::Bool=false) where T
    _check_order(order)
    _check_context(pot)
    isodd(order) && return zeros(T, order ÷ 2 + 2)
    return only(_epolys(pot, order:order, threaded))
end

"""
    energy_polynomials(pot, maxorder; threaded=false)

Return the energy polynomials ε^(l)(ν) for l = 0, …, `maxorder` as a vector of
coefficient vectors. Entry `l+1` equals [`find_epoly`](@ref)`(pot, l)`, including
the zero vectors for odd orders and orders that cannot be formed.

All orders share the same solves, so this is much faster than calling `find_epoly`
per order. `threaded` and the accuracy are as described there. Throws
`ArgumentError` for negative `maxorder`.

If the terms of a floating-point potential are too far apart in strength for one
of the orders, its polynomial is computed in `BigFloat` with one warning, or the
call throws for a `BigFloat` potential, as in [`energy_coeffs`](@ref). All orders
share the scales set by `maxorder`, so this can happen where `find_epoly` alone
does not need it. The two results can then differ by rounding errors.

# Example
```julia
pot    = Potential([1//2, 0//1, 1//1])   # V = x²/2 + x⁴
epolys = energy_polynomials(pot, 4)
epolys[3]                                # ε₂(ν): Rational{BigInt}[3//4, 3//2, 3//2]
```
"""
function energy_polynomials(pot::Potential, maxorder::Int; threaded::Bool=false)
    _check_order(maxorder)
    _check_context(pot)
    return _epolys(pot, 0:maxorder, threaded)
end

# Energy polynomials for each order in the range `orders`. Only the orders that do
# not vanish need a solve. Interpolation is exact for rationals, but in floating
# point it amplifies rounding errors by many orders of magnitude.
function _epolys(pot::Potential{T}, orders, threaded) where T
    epolys = [zeros(T, l ÷ 2 + 2) for l in orders]
    iszero(first(orders)) && (epolys[1] = T[pot.ω * (one(T)/2), pot.ω])
    degrees = _relative_degrees(pot, last(orders))
    nonzero = [l for l in orders if l > 0 && iseven(l) && degrees[l+1] >= 0]
    isempty(nonzero) && return epolys
    epolys[nonzero .- first(orders) .+ 1] = T <: AbstractFloat ? _direct_epolys(pot, nonzero) :
                                            _interpolated_epolys(pot, nonzero, threaded)
    return epolys
end

# Energy polynomials for the given even orders, interpolated from one solve per level.
function _interpolated_epolys(pot::Potential{T}, orders, threaded) where T
    n = _top_level(last(orders)) + 1
    samples = Matrix{T}(undef, n, length(orders))      # ε_l(ν) in [ν+1, i], l = orders[i]
    plan = _energy_plan(pot, n-1, last(orders))
    workers = threaded ? min(n, Threads.nthreads()) : 1
    if workers == 1
        _sample_energies!(samples, pot, plan, orders, 0:n-1)
    else
        @sync for worker in 1:workers
            Threads.@spawn _sample_energies!(samples, pot, plan, orders, worker-1:workers:n-1)
        end
    end
    return [_interpolate_epoly(samples[1:_top_level(l)+1, i], l ÷ 2 + 1) for (i, l) in enumerate(orders)]
end

# Highest level that `_interpolate_epoly` needs for even order l: half the degree
# l/2+1 of the polynomial, rounded down.
_top_level(l) = (l ÷ 2 + 1) ÷ 2

# Fill in the energies at `levels`, for each order only as far as _top_level.
function _sample_energies!(samples, pot::Potential, plan, orders, levels)
    for ν in levels
        first_needed = findfirst(l -> _top_level(l) >= ν, orders)
        needed = first_needed:length(orders)
        samples[ν+1, needed], _ = _energies(pot, plan, ν, @view orders[needed])
    end
    return nothing
end

# Coefficients of the energy polynomial of the given degree from its values `dd`
# at ν = 0, 1, …, degree÷2. Overwrites `dd`.
function _interpolate_epoly(dd::Vector{T}, degree) where T
    # The oscillator automorphism a ↦ i a†, a† ↦ i a sends H(g) to
    # -H(ig) and the number operator N to -N-1. Thus ε_l(-ν-1) =
    # (-1)^(l/2+1) ε_l(ν). Interpolate the even part in z = ν(ν+1).
    odd = isodd(degree)
    n = length(dd)
    half = one(T)/2
    if odd
        for i in 1:n
            dd[i] /= i - 1 + half
        end
    end

    # z_i - z_(i-k) = k(2i-k+1) for zero-based nodes i.
    for k = 1:n-1, i = n:-1:k+1
        dd[i] = (dd[i] - dd[i-1]) / (k * (2i - k - 1))
    end
    # Convert directly to the ν basis by multiplying each Horner step by
    # z-z_(k-1) = ν²+ν-(k-1)k. Descending j preserves unprocessed entries.
    coeffs = zeros(T, degree+1)
    coeffs[1] = dd[n]
    len = 1
    for k = n-1:-1:1
        z = (k-1) * k
        for j = len:-1:1
            c = coeffs[j]
            coeffs[j+2] += c
            coeffs[j+1] += c
            coeffs[j] = -z * c
        end
        coeffs[1] += dd[k]
        len += 2
    end
    if odd
        for j = len:-1:1
            c = coeffs[j]
            coeffs[j+1] += c
            coeffs[j] = half * c
        end
    end
    return coeffs
end

# Polynomial Σ_i c[i+1]·u^i with the arithmetic that _scaled_energies needs. The
# last two methods only take a constant polynomial or a number as second argument.
struct _Poly{S}
    c::Vector{S}
end
_Poly{S}(a::Int) where S = _Poly(S[a])
Base.zero(::Type{_Poly{S}}) where S = _Poly(S[])
Base.one(::Type{_Poly{S}}) where S = _Poly(S[1])
Base.:*(a::Int, p::_Poly) = _Poly(a * p.c)
Base.:*(p::_Poly, a::Int) = a * p
_accumulator(::Type{_Poly{S}}) where S = _Poly(S[])
function _muladd!(s::_Poly{S}, a::_Poly{S}, b::_Poly{S}) where S
    (isempty(a.c) || isempty(b.c)) && return s
    while length(s.c) < length(a.c) + length(b.c) - 1
        push!(s.c, zero(S))
    end
    @inbounds for i in eachindex(a.c), j in eachindex(b.c)
        s.c[i+j-1] = muladd(a.c[i], b.c[j], s.c[i+j-1])
    end
    return s
end
_mul!(s::_Poly, a::_Poly) = (s.c .*= only(a.c); s)
_divexact!(s::_Poly, d::Int) = (s.c ./= d; s)

# Energy polynomials of a floating-point potential for the given even orders from one
# solve. If s² is proportional to K = 2ν+1, the level enters the moment recurrence
# only through q ∝ u = 1/K², so running it on polynomials in u gives e_l(u) and
#   ε_l(ν) ∝ K^(l/2+1)·e_l(1/K²).
# See section 5 of docs/moment-energies.md. s² ~ √N/(2ω) at K = 1 keeps both the
# highest and the lowest coefficients in range. An order with a coefficient that may
# have underflowed is taken from BigFloat as a whole.
function _direct_epolys(pot::Potential{T}, orders) where T
    N = last(orders)
    plan = _energy_plan(pot, 0, N; spread=sqrt(N + 2))
    q = _Poly([zero(plan.q), plan.q])
    e = _scaled_energies(_EnergyPlan(N, plan.active, plan.reachable, [_Poly([w]) for w in plan.w],
                                     q, _ -> _Poly([plan.level(0)]), plan.unscale), 0)
    epolys = [T[plan.unscale(x, l) for x in _expand_epoly(e[l+1].c, l ÷ 2 + 1)] for l in orders]
    affected = findall(l -> any(x -> _underflows(plan, x, l), e[l+1].c), orders)
    isempty(affected) && return epolys
    epolys[affected] = [T.(p) for p in _direct_epolys(_bigfloat_potential(pot), orders[affected])]
    _warn_bigfloat(T)
    return epolys
end

# Coefficients in ν of Σ_i c[i+1]·K^(degree-2i) with K = 2ν+1, by Horner's scheme.
function _expand_epoly(c::Vector{S}, degree) where S
    p = zeros(S, degree+1)
    for k in 0:degree
        for j in degree+1:-1:2
            p[j] += 2p[j-1]
        end
        iseven(k) && k÷2 < length(c) && (p[1] += c[k÷2+1])
    end
    return p
end

# Before v1.2 the order came first. Keep that form working until the next major release.
@deprecate find_epoly(order::Int, pot::Potential) find_epoly(pot, order)

"""
    epoly_taylor_derivatives(epoly)

Return the derivatives of the energy polynomial `epoly` evaluated at ν = 0.

Given `epoly = [c_0, c_1, …, c_n]` representing the polynomial ∑ c_k · ν^k,
the k-th output element (1-indexed) is k! · c_k, i.e. the k-th derivative of
the polynomial at ν = 0. Output length is `length(epoly) - 1` (the constant
term c_0 is not a derivative). The output element type is the promoted type
of all coefficients, so `Float64`, `BigFloat` and `Rational{BigInt}` inputs
keep their type. Throws `InexactError` if a derivative overflows a fixed-width
integer type.
"""
function epoly_taylor_derivatives(epoly)
    isempty(epoly) && throw(ArgumentError("epoly must be non-empty"))
    T = mapreduce(typeof, promote_type, epoly)
    ds = Vector{T}(undef, length(epoly)-1)
    fact = big(1)
    for k in eachindex(ds)
        fact *= k
        ds[k] = _times_factorial(T, fact, epoly[k+1])
    end
    return ds
end

# k!·c in type T, with k! given as a BigInt. For floats, k! can overflow T while
# the product does not. Then shift k! into the range of T, multiply, and undo the
# shift. Converting k! to T first keeps the result independent of the BigFloat
# precision.
_times_factorial(::Type{T}, fact::BigInt, c) where T = T(fact * c)
function _times_factorial(::Type{T}, fact::BigInt, c) where T<:AbstractFloat
    f = T(fact)
    isfinite(f) && return f * c
    shift = ndigits(fact, base=2) - exponent(floatmax(T))
    return ldexp(T(fact >> shift) * c, shift)
end

"""
    evaluate_epoly(n, epoly)

Evaluate the energy polynomial `epoly` at `n`.

`epoly` is a coefficient vector [c_0, c_1, ..., c_m], lowest power first,
representing ∑_k c_k · n^k. `n` may be any number, e.g. a non-integer level
such as `1//2`.
"""
function evaluate_epoly(n::Number, epoly)
    isempty(epoly) && throw(ArgumentError("epoly must be non-empty"))
    return evalpoly(n, epoly)
end

end # module BenderWu
