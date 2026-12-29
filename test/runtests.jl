using Aqua, CSV, ProlfquaNormalization, Test

fixture(name) = CSV.File(joinpath(@__DIR__, "reference", "fixtures", name * ".csv"))
function matrix(name)
    file = fixture(name)
    reduce(hcat, [Float64.(coalesce.(file[col], NaN)) for col in propertynames(file)])
end

function same_matrix(actual, expected)
    @test isequal(isnan.(actual), isnan.(expected))
    ok = isfinite.(expected)
    @test all(isapprox.(actual[ok], expected[ok]; rtol = 1e-8, atol = 1e-10))
end

@testset "ProlfquaNormalization" begin
    @testset "R reference" begin
        raw = matrix("raw")
        factors = fixture("divisors")
        for name in ("tic", "median", "pqn")
            calculated = normalization_factors(raw, name)
            @test calculated.divisor ≈ factors[Symbol(name)] rtol = 1e-10
        end
        pqn = normalization_factors(raw, "pqn")
        @test pqn.quotient ≈ factors.quotient rtol = 1e-10
        @test pqn.tic ≈ factors.tic rtol = 1e-10
        for (name, method) in pairs(normalization_methods())
            input = method.input_scale == "raw" ? raw : log2.(raw)
            @testset "$name" begin
                @test method.label isa String && !isempty(method.label)
                same_matrix(method.fun(input), matrix(string(name)))
            end
        end
        logged = log2.(raw)
        same_matrix(logged .- normalize_loessf(logged), matrix("loessf_trend"))
        @test isequal(raw, matrix("raw"))
    end
    @testset "Raw zeros, missing observations and undefined divisors" begin
        x = [0 3 3; 2 6 missing; 4 9 5]
        @test normalization_factors(x, "tic").divisor == [0.75, 2.25, 1]
        @test normalization_factors(x, "median").divisor == [0.5, 1.5, 1]
        @test normalize_median(x)[1, 1] == 0
        @test isnan(normalize_median(x)[2, 3])
        @test normalize_pqn([1 2 1; 2 4 2; 3 6 15]) ≈ [2 2 2; 4 4 4; 6 6 30]
        @test_throws ArgumentError normalize_median([0 1; 0 2; 1 3])
        @test_throws ArgumentError normalize_tic([1 NaN; 2 NaN])
        @test_throws ArgumentError normalize_tic([-1 2; 3 4])
        @test_throws ArgumentError normalize_pqn([1 0; 2 0])
        @test_throws ArgumentError normalize_rlrma(ones(3, 2))
        @test_throws ArgumentError normalize_rlr([1 1 2; 2 2 2; 3 3 2])
    end
    @testset "Residual scaling" begin
        r = 1:7
        e = [1, -1, -1, 0, 1, 1, -1]
        x = hcat(r, r, 2 .+ 0.8 .* r .+ e)
        @test normalize_rlr(x)[:, 3] ≈ r .+ e ./ 0.8
        @test normalize_rlrma(x)[:, 3] ≈ r .+ e
    end
    Aqua.test_all(ProlfquaNormalization)
end
