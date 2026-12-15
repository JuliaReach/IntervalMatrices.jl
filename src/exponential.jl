# ==========================================
# Interface for interval matrix exponential
# ==========================================

abstract type AbstractExponentiationMethod end

# compute e^{At} using the given algorithm `alg`
function Base.exp(A::IntervalMatrix{T,Interval{T}}, t=one(T);
                  alg::AbstractExponentiationMethod=ScaleAndSquare(5, 4)) where {T}
    return _exp(alg, A, t)
end

# ==============================================================================
# Matrix exponential using over (or under) approx of the truncated Taylor series
# ==============================================================================

"""
    TaylorOverapproximation <: AbstractExponentiationMethod

Matrix exponential overapproximation using a truncated Taylor series.

### Fields

- `p` -- order of the approximation
"""
struct TaylorOverapproximation <: AbstractExponentiationMethod
    p::Int
end

function _exp(alg::TaylorOverapproximation, A::IntervalMatrix{T}, t=one(T)) where {T}
    return exp_overapproximation(A, t, alg.p)
end

"""
    TaylorUnderapproximation <: AbstractExponentiationMethod

Matrix exponential underapproximation using a truncated Taylor series.

### Fields

- `p` -- order of the approximation
"""
struct TaylorUnderapproximation <: AbstractExponentiationMethod
    p::Int
end

function _exp(alg::TaylorUnderapproximation, A::IntervalMatrix{T}, t=one(T)) where {T}
    return exp_underapproximation(A, t, alg.p)
end

"""
    exp_overapproximation(A::IntervalMatrix{T}, t, p)

Overapproximation of the exponential of an interval matrix, `exp(A*t)`,
using a truncated Taylor series.

### Input

- `A` -- interval matrix
- `t` -- exponentiation factor
- `p` -- order of the approximation

### Output

A matrix enclosure of `exp(A*t)`, i.e. an interval matrix `M = (m_{ij})`
such that `[exp(A*t)]_{ij} ⊆ m_{ij}`.

### Algorithm

See [AlthoffSB07; Theorem 1](@citet).
"""
function exp_overapproximation(A::IntervalMatrix{T}, t, p) where {T}
    n = checksquare(A)
    S = _truncated_exponential_series(A, t, p; n=n)
    E = _exp_remainder(A, t, p; n=n)
    return S + E
end

# Upper bound on X * Y / k for nonnegative square matrices.
function _upper_product(X, Y, k)
    return sup.((interval.(X) * interval.(Y)) ./ k)
end

function _upper_product(X::Matrix{T}, Y::Matrix{T}, k) where {T<:Union{Float32,Float64}}
    n = size(X, 2)
    isone(n) && return fill(sup(interval(X[1]) * interval(Y[1]) / k), 1, 1)
    factor = sup(one(T) / interval(T, k))
    product = zeros(T, n, n)
    @inbounds for j in 1:n, h in 1:n
        y = Y[h, j]
        iszero(y) && continue
        @simd for i in 1:n
            product[i, j] = fma(X[i, h], y, product[i, j])
        end
    end
    @inbounds for j in 1:n, i in 1:n
        x = product[i, j]
        # The nonnegative partial sums can only increase. Each fused step is
        # within one ulp of its result, hence within one ulp of the final sum.
        # A rounded zero can be either structural or caused by underflow.
        if !iszero(x) || any(h -> !iszero(X[i, h]) && !iszero(Y[h, j]), 1:n)
            product[i, j] = nextfloat(nextfloat(x, n) * factor)
        end
    end
    return product
end

_upper_sum(x, y) = sup(interval(x) + interval(y))

function _upper_sum(x::T, y::T) where {T<:Union{Float32,Float64}}
    s = x + y
    # For a finite sum, subtracting the larger nonnegative addend is exact.
    return s - max(x, y) < min(x, y) ? nextfloat(s) : s
end

_remainder_interval(::Type{T}, y) where {T} = interval(T, -y, y)

function _remainder_interval(::Type{Rational{S}}, y) where {S<:Integer}
    T = Rational{S}
    if iszero(y) || !isfinite(y) || !isbitstype(S)
        return interval(T, -y, y)
    elseif y > typemax(S)
        return interval(T, -Inf, Inf)
    end
    # Round upward on a dyadic grid whose numerator and denominator fit S.
    # Converting a tiny positive float directly can round its radius to zero.
    bits = ndigits(typemax(S); base=2) - 1
    shift = max(0, bits - max(0, last(frexp(y))))
    denominator = big(1) << shift
    radius = ceil(BigInt, Rational{BigInt}(y) * denominator) // denominator
    return interval(T, -radius, radius)
end

# Implementation of [AlthoffKS11; Prop. 1](@citet).
function _exp_remainder(A::IntervalMatrix{T}, t, p; n=checksquare(A)) where {T}
    E = Matrix{Interval{T}}(undef, n, n)
    iszero(n) && return IntervalMatrix(E)
    bound_type = T <: Rational ? BigFloat : T
    magnitude = max.(abs.(inf(A)), abs.(sup(A)))
    B = sup.(interval.(bound_type, magnitude) .* abs(interval(t)))

    # Sum the omitted, nonnegative Taylor terms directly. Subtracting the
    # polynomial from exp(B) loses the remainder once it approaches roundoff.
    term = B
    k = max(p, 0) + 1
    for i in 2:k
        term = _upper_product(term, B, i)
    end
    tail = copy(term)
    while true
        if any(x -> !isfinite(x), tail)
            fill!(E, interval(T, -Inf, Inf))
            return IntervalMatrix(E)
        end
        k += 1
        term = _upper_product(term, B, k)
        all(iszero, term) && break

        # If term + U * B / (k + 1) <= U, then U bounds the remaining
        # series entrywise: each later term has an even larger divisor.
        budget = map(x -> iszero(x) ? zero(x) : 4n * Base.eps(float(x)), tail)
        if all(term .<= budget)
            rest = _upper_sum.(term, _upper_product(budget, B, k + 1))
            if all(rest .<= budget)
                tail .= _upper_sum.(tail, rest)
                break
            end
        end
        tail .= _upper_sum.(tail, term)
    end
    for i in eachindex(E)
        E[i] = _remainder_interval(T, tail[i])
    end
    return IntervalMatrix(E)
end

# Estimates the sum of the series in the matrix exponential. See
# [AlthoffSB08; Theorem 1](@citet).
function _exp_remainder_series(A::IntervalMatrix{T}, t, p; n=checksquare(A)) where {T}
    nA = opnorm(A, Inf)
    c = nA * t / (p + 2)
    @assert c < 1 "the remainder of the matrix exponential could not be " *
                  "computed because a convergence condition is not satisfied: $c ≥ 1 " *
                  "but it should be smaller than 1; try choosing a larger order"
    Γ = IntervalMatrix(fill(interval(-one(T), one(T)), (n, n)))
    return Γ * ((nA * t)^(p + 1) * (1 / factorial(p + 1) * 1 / (1 - c)))
end

"""
    exp_underapproximation(A::IntervalMatrix{T}, t, p) where {T}

Underapproximation of the exponential of an interval matrix, `exp(A*t)`, using a
truncated Taylor series expansion.

### Input

- `A` -- interval matrix
- `t` -- exponentiation factor
- `p` -- order of the approximation

### Output

An underapproximation of `exp(A*t)`, i.e. an interval matrix `M = (m_{ij})`
such that `m_{ij} ⊆ [exp(A*t)]_{ij}`.

### Algorithm

See [AlthoffSB07; Theorem 2](@citet).
"""
function exp_underapproximation(A::IntervalMatrix{T}, t, p) where {T}
    @assert p > 1 "the order $p < 2 is not supported"
    n = checksquare(A)

    Y = zeros(n, n)
    LA = inf(A)
    Aⁱl = LA^2
    Z = zeros(n, n)
    RA = sup(A)
    Aⁱr = RA^2
    fact_num = t^2
    fact_denom = 2
    for i in 3:p
        fact_num *= t
        fact_denom *= i
        fact = fact_num / fact_denom
        Aⁱl *= LA
        Y += Aⁱl * fact
        Aⁱr *= RA
        Z += Aⁱr * fact
    end

    B = IntervalMatrix{T}(undef, n, n)
    @inbounds for j in 1:n
        for i in 1:n
            minYZ = min(Y[i, j], Z[i, j])
            maxYZ = max(Y[i, j], Z[i, j])
            B[i, j] = interval(minYZ, maxYZ)
        end
    end

    W = quadratic_expansion(A, t, t^2 / 2)
    res = W + B

    # add identity matrix implicitly
    for i in 1:n
        @inbounds res[i, i] += one(T)
    end
    return res
end

"""
    quadratic_expansion(A::IntervalMatrix, α::Real, β::Real)

Compute the quadratic expansion of an interval matrix, ``αA + βA^2``, using
interval arithmetic.

### Input

- `A` -- interval matrix
- `α` -- linear coefficient
- `β` -- quadratic coefficient

### Output

An interval matrix that encloses ``B := αA + βA^2``.

### Algorithm

This a variation of the algorithm in [KoshelevaKMN05; Section 6](@citet). If ``A = (aᵢⱼ)`` and
``B := αA + βA^2 = (bᵢⱼ)``, the idea is to compute each ``bᵢⱼ`` by factoring
out repeated expressions (thus the term *single-use expressions*).

First, let ``i = j``. In this case,

```math
bⱼⱼ = β\\sum_\\{k, k ≠ j} a_{jk} a_{kj} + (α + βa_{jj}) a_{jj}.
```

Now consider ``i ≠ j``. Then,

```math
bᵢⱼ = β\\sum_\\{k, k ≠ i, k ≠ j} a_{ik} a_{kj} + (α + βa_{ii} + βa_{jj}) a_{ij}.
```
"""
function quadratic_expansion(A::IntervalMatrix, α::Real, β::Real)
    B = similar(A)
    n = checksquare(A)

    # case i = j
    @inbounds for j in 1:n
        B[j, j] = quadratic_expansion(A[j, j], α, β)
        for k in 1:n
            k == j && continue
            B[j, j] += β * (A[j, k] * A[k, j])
        end
    end

    # case i ≠ j
    @inbounds for j in 1:n
        for i in 1:n
            i == j && continue
            B[i, j] = A[i, j] * (α + β * (A[j, j] + A[i, i]))
            for k in 1:n
                (k == i || k == j) && continue
                B[i, j] += β * (A[i, k] * A[k, j])
            end
        end
    end
    return B
end

function quadratic_expansion(x::Interval, α::Real, β::Real)
    iszero(β) && return α * x

    return ((2 * β * x + α)^2 - α^2) / (4 * β)
end

function _truncated_exponential_series(A::IntervalMatrix{T}, t, p::Integer;
                                       n=checksquare(A)) where {T}
    step = interval(t)
    if p == 0
        # index i = 0 (identity matrix)
        return IntervalMatrix(interval(one(T)) * I, n)
    elseif p == 1
        # index i = 1
        S = A * t
    else
        # indices i = 1 and i = 2
        S = quadratic_expansion(A, step, step^2 / 2)
    end

    # index i = 0, (identity matrix, added implicitly)
    for i in 1:n
        S[i, i] += one(T)
    end

    if p < 3
        return S
    end

    # indices i >= 3
    pow = IntervalMatrixPower(A)
    coeff = step^2 / 2
    term = increment!(pow) * coeff
    for i in 3:p
        coeff = (coeff * step) / i
        if !isnothing(pow)
            Aⁱ = increment!(pow)
            if isfinite(sup(abs(coeff))) && !iszero(inf(abs(coeff))) &&
               all(x -> isfinite(inf(x)) && isfinite(sup(x)), Aⁱ)
                term = Aⁱ * coeff
                S += term
                continue
            end
            # The product can be finite even when a power or its coefficient
            # is outside the endpoint type's range. Keep their quotient together.
            pow = nothing
        end
        term = term * (A * (step / i))
        S += term
    end

    return S
end

# ==============================================================
# Matrix exponential using the scaling and squaring method
# ==============================================================

"""
    ScaleAndSquare <: AbstractExponentiationMethod

### Fields

- `l` -- scaling-and-squaring order
- `p` -- order of the approximation
"""
struct ScaleAndSquare <: AbstractExponentiationMethod
    l::Int
    p::Int
end

function _exp(alg::ScaleAndSquare, A::IntervalMatrix{T}, t=one(T)) where {T}
    return scale_and_square(A, alg.l, t, alg.p)
end

"""
    scale_and_square(A::IntervalMatrix{T}, l::Integer, t, p;
                     [validate]::Bool=true)

Compute the matrix exponential using scaling and squaring.

### Input

- `A` -- interval matrix
- `l` -- scaling-and-squaring order
- `t` -- non-negative time value
- `p` -- order of the approximation
- `validate` -- (optional; default: `true`) option to validate the precondition
                of the algorithm

### Algorithm

We use the algorithm in [GoldsztejnN14; Section 4.3](@citet), which first scales `A` by factor
``2^{-l}``, computes the matrix exponential for the scaled matrix, and then
squares the result ``l`` times.

```math
    \\exp(A * 2^{-l})^{2^l}
```
"""
function scale_and_square(A::IntervalMatrix{T}, l::Integer, t, p;
                          validate::Bool=true) where {T}
    if validate
        nA = opnorm(A, Inf) * t
        c = (p + 2) * 2.0^l
        if c <= nA
            throw(ArgumentError("the precondition for the " *
                                "scaling-and-squaring algorithm is not satisfied: $c <= $nA; " *
                                "try choosing a larger order"))
        end
    end

    A_scaled = A / interval(T(2))^l
    E = exp_overapproximation(A_scaled, t, p)
    for i in 1:l
        E = square(E)
    end
    return E
end

# ==========================================
# Matrix exponential using Horner's method
# ==========================================

"""
    Horner <: AbstractExponentiationMethod

Matrix exponential using Horner's method.

### Fields

- `K` -- number of expansions in the Horner scheme
"""
struct Horner <: AbstractExponentiationMethod
    K::Int
end

function _exp(alg::Horner, A::IntervalMatrix{T}, t=one(T)) where {T}
    At = isone(t) ? A : A * t
    return horner(At, alg.K)
end

"""
    horner(A::IntervalMatrix{T}, K::Integer; [validate]::Bool=true)

Compute the matrix exponential using the Horner scheme.

### Input

- `A` -- interval matrix
- `K` -- number of expansions in the Horner scheme
- `validate` -- (optional; default: `true`) option to validate the precondition
                of the algorithm

### Algorithm

We use the algorithm in [GoldsztejnN14; Section 4.2](@citet).
"""
function horner(A::IntervalMatrix{T}, K::Integer;
                validate::Bool=true) where {T}
    if validate
        if K <= 0
            throw(ArgumentError("the Horner evaluation requires a positive " *
                                "number of expansions but received $K"))
        end
        nA = opnorm(A, Inf)
        c = K + 2
        if c <= nA
            throw(ArgumentError("the precondition for the Horner-scheme " *
                                "algorithm is not satisfied: $c <= $nA; " *
                                "try choosing a larger order"))
        end
    end

    n = checksquare(A)
    Iₙ = IntervalMatrix(interval(one(T)) * I, n)
    H = Iₙ + A / K
    for i in (K - 1):-1:1
        H = Iₙ + A / i * H
    end

    # remainder; ref [GoldsztejnN14] uses a less precise computation here
    R = _exp_remainder(A, one(T), K)

    return H + R
end
