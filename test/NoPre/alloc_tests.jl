using GeometricIntegratorsDiffEq
using AllocCheck
using Test

@testset "Allocation-free helper functions" begin
    # Test that algorithm method dispatch is allocation-free
    @testset "get_method_from_alg" begin
        @test begin
            @check_allocs checkf1(::GIEuler) = GeometricIntegratorsDiffEq.get_method_from_alg(GIEuler())
            true
        end

        @test begin
            @check_allocs checkf2(::GIMidpoint) = GeometricIntegratorsDiffEq.get_method_from_alg(GIMidpoint())
            true
        end

        @test begin
            @check_allocs checkf3(::GIImplicitMidpoint) = GeometricIntegratorsDiffEq.get_method_from_alg(GIImplicitMidpoint())
            true
        end

        @test begin
            @check_allocs checkf4(::GIRK4) = GeometricIntegratorsDiffEq.get_method_from_alg(GIRK4())
            true
        end

        @test begin
            @check_allocs checkf5(::GISymplecticEulerA) = GeometricIntegratorsDiffEq.get_method_from_alg(GISymplecticEulerA())
            true
        end
    end
end
