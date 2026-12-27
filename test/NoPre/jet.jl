using GeometricIntegratorsDiffEq
using JET
using Test

@testset "JET static analysis" begin
    @testset "get_method_from_alg type stability" begin
        # Test that get_method_from_alg is type-stable for key algorithms
        # Using @test_opt to check for type instabilities

        # Explicit methods
        @test_opt target_modules = (GeometricIntegratorsDiffEq,) GeometricIntegratorsDiffEq.get_method_from_alg(GIEuler())
        @test_opt target_modules = (GeometricIntegratorsDiffEq,) GeometricIntegratorsDiffEq.get_method_from_alg(GIMidpoint())
        @test_opt target_modules = (GeometricIntegratorsDiffEq,) GeometricIntegratorsDiffEq.get_method_from_alg(GIRK4())

        # Implicit methods
        @test_opt target_modules = (GeometricIntegratorsDiffEq,) GeometricIntegratorsDiffEq.get_method_from_alg(GIImplicitEuler())
        @test_opt target_modules = (GeometricIntegratorsDiffEq,) GeometricIntegratorsDiffEq.get_method_from_alg(GIImplicitMidpoint())

        # Parameterized methods
        @test_opt target_modules = (GeometricIntegratorsDiffEq,) GeometricIntegratorsDiffEq.get_method_from_alg(GIGLRK(2))
        @test_opt target_modules = (GeometricIntegratorsDiffEq,) GeometricIntegratorsDiffEq.get_method_from_alg(GIRadauIA(2))
        @test_opt target_modules = (GeometricIntegratorsDiffEq,) GeometricIntegratorsDiffEq.get_method_from_alg(GILobattoIIIA(2))

        # Symplectic methods
        @test_opt target_modules = (GeometricIntegratorsDiffEq,) GeometricIntegratorsDiffEq.get_method_from_alg(GISymplecticEulerA())
        @test_opt target_modules = (GeometricIntegratorsDiffEq,) GeometricIntegratorsDiffEq.get_method_from_alg(GISymplecticEulerB())
    end
end
