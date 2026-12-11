using Test

@testset "path-local tube certificates" begin
    first_result = certify_root(problem,root36)
    @test first_result.ok && all(first_result.links)
    @test length(first_result.links) == length(first_result.tubes)-1
    @test length(first_result.attempts) == sum(first_result.counts.v[1:2])
    @test first_result.tubes[end].b === first_result.endpoint
    audit_tubes(first_result)
    before = read(ENV["TUBE_AUDIT"])
    second = certify_root(problem,root36)
    @test first_result.attempts !== second.attempts
    @test second.ok && first_result.counts.v == second.counts.v
    audit_tubes(second)
    @test read(ENV["TUBE_AUDIT"]) == before
    empty!(second.attempts)
    audit_tubes(first_result)
    @test read(ENV["TUBE_AUDIT"]) == before
    failed = certify_from_trace(problem,root36,(success=false,))
    @test !failed.ok && isnothing(failed.endpoint)
    @test isempty(failed.links) && isempty(failed.tubes) && isempty(failed.attempts)
    println("RESULT tubes=",length(first_result.tubes)," rejected=",first_result.counts.v[2],
            " links=",length(first_result.links)," endpoint=",first_result.endpoint.t)
end
