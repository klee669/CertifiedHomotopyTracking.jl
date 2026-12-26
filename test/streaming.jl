@testset "Certified paths and streaming replay" begin
    @variables x t
    input = PolynomialInput(compile_homotopy([x^2-1-t], [x], t); precision=128)
    plan = prepare_certifier(input)
    visits = Int[]
    starts = ((push!(visits, i); [i]) for i in (1,-1))
    paths = certified_paths(plan, starts; certification_chart=:affine, show_display=false)
    @test isempty(visits)
    positive, state = iterate(paths)
    @test visits == [1]
    negative, state = iterate(paths, state)
    @test visits == [1,-1] && isnothing(iterate(paths,state))
    for (i,r) in ((1,positive),(-1,negative))
        ref = certify_posteriori(plan,[i]; certification_chart=:affine, show_display=false)
        @test ref.success && r.success && ref.counts == r.counts && ref.links == r.links
        @test all(isequal.(ref.endpoint_region,r.endpoint_region))
    end

    tr = positive.hc_trace
    outcomes = collect(certified_paths(input, ([-1],[1]); trace=tr, certification_chart=:affine))
    @test !outcomes[1].success && outcomes[2].success
    for policy in (:eager,:lazy), version in (1,2)
        r = certify_posteriori(plan, [1]; trace=tr, node_policy=policy, certification_chart=:affine)
        io = IOBuffer()
        save_certificate(r,io; version)
        data = String(take!(io))
        expected = verify_certificate(input,[1],IOBuffer(data))
        buf = IOBuffer(data)
        actual = verify_certificate(input,[1],buf; streaming=true)
        @test isopen(buf) && eof(buf)
        @test actual.success && isequal(actual,expected)
        for bad in (data*"extra", data[1:end-15], "", replace(data,"T 2 "=>"T 9 ", "T 3 "=>"T 9 "))
            v = verify_certificate(input,[1],IOBuffer(bad); streaming=true)
            @test !v.success && v.status == :invalid_format && isempty(v.endpoint_region)
        end
        @test_throws DimensionMismatch verify_certificate(input,[],IOBuffer(data); streaming=true)
    end

    # More than one tube; a late corrupt record must not certify a prefix.
    H = PolynomialInput(compile_homotopy([x^2-1], [x], t); precision=128)
    trace = (; success=true, trace=[(; t=k//16,x=[1]) for k in 0:16])
    r = certify_posteriori(H,[1]; trace, node_policy=:eager)
    @test r.success && length(r.tubes) > 1
    io = IOBuffer()
    save_certificate(r,io)
    data = String(take!(io))
    lines = split(chomp(data),'\n')
    # Opposite endpoints of x^2=1 force the Hermite midpoint through x=0.
    bad = join([lines[1:end-1];replace(lines[end],"1 0 0 0"=>"-1 0 0 0")], "\n")
    check = verify_certificate(H,[1],IOBuffer(bad); streaming=true)
    @test !check.success && isempty(check.endpoint_region)
    @test check.failed_tube == length(r.tubes) && check.status == :inverse_failed
    @test isequal(check, verify_certificate(H,[1],IOBuffer(bad)))
    @test !isempty(last(r.tubes).inside)
    badinside = join([lines[1:end-2];replace(lines[end-1],"1 0 0 0"=>"-1 0 0 0");lines[end]], "\n")
    check = verify_certificate(H,[1],IOBuffer(badinside); streaming=true)
    @test check.failed_tube == length(r.tubes) && check.status == :containment_failed
    @test !check.success && isempty(check.endpoint_region)
    @test isequal(check, verify_certificate(H,[1],IOBuffer(badinside)))
    truncated = join(lines[1:end-1],"\n")
    mktempdir() do dir
        file = joinpath(dir,"chain.wit")
        write(file,data)
        tail = IOBuffer(data)
        jobs = (([1],file),([-1],file),([1],IOBuffer(truncated)),([1],tail))
        it = verify_certificates(H,jobs)
        firstcheck, s = iterate(it)
        @test firstcheck.success && position(tail)==0
        @test iterate(it,s)[1].status == :start_mismatch
        checks = collect(it)
        @test [v.status for v in checks] == [:success,:start_mismatch,:invalid_format,:success]
        @test isequal(checks[1],checks[4])
        @test_throws SystemError first(verify_certificates(H, (([1],file*".missing"),)))
    end
end
