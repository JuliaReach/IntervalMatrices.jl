@testset "Interval matrix methods" begin
    m = IntervalMatrix([interval(-1.1, 0.9) interval(-4.1, -3.9);
                        interval(3.8, 4.2) interval(0, 0.9)])
    @test opnorm(m) == opnorm(m, Inf) ≈ 5.2
    @test opnorm(m, 1) ≈ 5.3
    @test_throws ArgumentError opnorm(m, 2)

    l = inf(m)
    r = sup(m)
    c = mid(m)
    d = diam(m)
    rad = radius(m)
    m2 = copy(m)
    @test m2 isa IntervalMatrix && m.mat ⩵ m2.mat
    @test l == inf.(m) && r == sup.(m) && c == mid.(m)
    @test d ≈ r - l
    @test rad ≈ d / 2

    sm = scale(m, 2.0)
    @test sm ⩵ 2.0 .* m
    @test sm ≠ m
    scale!(m, 2.0) # in-place
    @test sm ⩵ m

    m3 = IntervalMatrix([interval(-2, 2) interval(-2, 0); interval(0, 2) interval(-1, 1)])
    m4 = IntervalMatrix([interval(-1, 1) interval(-1, 1); interval(-1, 1) interval(-2, 2)])
    @test m3 ∩ m4 ⩵
          IntervalMatrix([interval(-1, 1) interval(-1, 0); interval(0, 1) interval(-1, 1)])
    @test m3 ∪ m4 ⩵
          IntervalMatrix([interval(-2, 2) interval(-2, 1); interval(-1, 2) interval(-2, 2)])
    @test diam_norm(m3) ≈ 6.0 # default diameter p-norm is Inf
    @test diam_norm(m3, 1) ≈ 6.0
end

@testset "Interval matrix membership" begin
    m = IntervalMatrix([interval(-1.1, 0.9) interval(-4.1, -3.9);
                        interval(3.9, 4.1) interval(-1.1, 0.9)])
    a1 = [0.0 -4; 4 0]
    a2 = [0.0 -3; 4 0]
    @test a1 ∈ m
    @test a2 ∉ m
end

@testset "Interval matrix inclusion" begin
    m1 = IntervalMatrix([interval(-1.1, 0.9) interval(-4.1, -3.9);
                         interval(3.9, 4.1) interval(-1.1, 0.9)])
    m2 = IntervalMatrix([interval(-1.2, 1) interval(-4.1, -3.9);
                         interval(3.9, 4.2) interval(-1.2, 0.9)])
    @test m1 ⊆ m2 && !(m2 ⊆ m1)
end

@testset "Interval matrix strict inclusion and interior" begin
    outer = IntervalMatrix([interval(1, 2) interval(3, 4)])
    mixed = IntervalMatrix([interval(1.5, 1.9) interval(3, 4)])
    touching = IntervalMatrix([interval(1, 1.5) interval(3.25, 3.75)])
    inside = IntervalMatrix([interval(1.25, 1.75) interval(3.25, 3.75)])
    outside = IntervalMatrix([interval(1.25, 1.75) interval(3, 5)])

    @test isstrictsubset(mixed, outer) && !isinterior(mixed, outer)
    @test isstrictsubset(touching, outer) && !isinterior(touching, outer)
    @test isstrictsubset(inside, outer) && isinterior(inside, outer)
    @test !isstrictsubset(outer, inside) && !isinterior(outer, inside)
    @test !isstrictsubset(outer, outer) && !isinterior(outer, outer)
    @test !isstrictsubset(outside, outer) && !isinterior(outside, outer)

    complex_outer = IntervalMatrix(complex.(outer.mat, outer.mat))
    complex_mixed = IntervalMatrix(complex.(inside.mat, outer.mat))
    @test isstrictsubset(complex_mixed, complex_outer)
    complex_inside = IntervalMatrix(complex.(inside.mat, inside.mat))
    @test isinterior(complex_inside, complex_outer)

    real_as_complex = IntervalMatrix(complex.(inside.mat, interval(0)))
    @test isstrictsubset(real_as_complex, outer)
    around_real = IntervalMatrix(complex.(outer.mat, interval(-1, 1)))
    @test isstrictsubset(inside, around_real) && isinterior(inside, around_real)
    @test !isstrictsubset(around_real, outer) && !isinterior(around_real, outer)

    empty = IntervalMatrix{Float64}(undef, 0, 2)
    @test !isstrictsubset(empty, empty) && isinterior(empty, empty)
    different = IntervalMatrix(reshape(outer.mat, 2, 1))
    @test_throws AssertionError isstrictsubset(outer, different)
    @test_throws AssertionError isinterior(outer, different)
end

@testset "Interval matrix rand" begin
    m = IntervalMatrix([interval(-1.1, 0.9) interval(-4.1, -3.9);
                        interval(3.9, 4.1) interval(-1.1, 0.9)])
    for i in 1:3
        # sample a random interval from the matrix (Base method)
        mr = rand(m)
        @test any(mr ⩵ y for y in m) && mr isa Interval

        # sample a concrete matrix instantiation
        ms = sample(m)
        @test ms ∈ m && ms isa Matrix
    end
end
