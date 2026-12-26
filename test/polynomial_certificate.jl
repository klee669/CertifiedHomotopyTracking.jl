@testset "Independent polynomial certificate replay" begin
    CH = CertifiedHomotopyTracking
    @variables x y t
    C = AcbField(128)
    problem(F, vars) = PolynomialInput(compile_homotopy(F, vars, t), C)
    trace(pts) = (; success=true, trace=[(; t=s, x=C.(z)) for (s,z) in pts])
    function encode(path; kwargs...)
        io = IOBuffer()
        save_certificate(path, io; kwargs...)
        return take!(io)
    end

    @testset "Independent shifts preserve all coefficients" begin
        P, v = Nemo.polynomial_ring(C, "v"; cached=false)
        S, (u, a, b) = Nemo.polynomial_ring(C, ["u", "a", "b"]; cached=false)
        # The two time coefficients share a spatial monomial. There is no
        # pure linear term in the second variable in either equation.
        equations = [(C(2,-1) + u)*a^3*b^2 - a, S(3)]
        curve = (; p=[1 + v^3, C(0,1)*v - 2], T=2 + v)
        before = deepcopy.(equations)
        centers = deepcopy.(curve.p)
        columns = CH._replay_columns(equations, curve, P, Val(2))
        for i in 0:3, j in 0:2
            expected = (C(2,-1) + curve.T) * binomial(3,i) * binomial(2,j) *
                       curve.p[1]^(3-i) * curve.p[2]^(2-j)
            (i,j) == (0,0) && (expected -= curve.p[1])
            (i,j) == (1,0) && (expected -= 1)
            @test columns[(i,j)][1] == expected
            @test columns[(i,j)][2] == P((i,j) == (0,0) ? 3 : 0)
        end
        @test all(isequal.(before, equations))
        @test all(isequal.(centers, curve.p))
        constant = CH._replay_columns([S(1), S(2)], curve, P, Val(2))
        @test all(iszero, constant[(1,0)]) && all(iszero, constant[(0,1)])

        R = ArbField(128)
        @test iszero(CH._replay_bound(P(), C, R))
        @test CH._replay_bound(P(C(3,4)), C, R) == R(5)
        # The middle Bernstein coefficient, not an endpoint, is maximal.
        @test CH._replay_bound(4v*(1-v), C, R) == R(2)
        @test CH._replay_bound(v^100, C, R) == R(1)
        work = CH._ReplayScratch(P,C,R)
        for f in [v^100, 4v*(1-v), P(7), P(), P(C(3,4)), v^4, 4v*(1-v), v^100]
            @test isequal(CH._replay_bound(f,C,R), CH._replay_bound(f,C,R,work))
        end
    end

    @testset "Merge, shared boundaries and strict parsing" begin
        input = problem([x^2-1], [x])
        tr = trace([(k//16, [1]) for k in 0:16])
        path = certify_posteriori(input, [1]; trace=tr, node_policy=:eager)
        data = encode(path)
        compact = encode(path; include_interior=false)
        @test startswith(String(copy(data)), "CHT-ROUCHE 2 allnodes ")
        @test_throws ArgumentError encode(path; version=3)
        legacy = encode(path; version=1)
        @test startswith(String(copy(legacy)), "CHT-ROUCHE 1 allnodes ")
        @test verify_certificate(input, [1], IOBuffer(legacy)).success
        @test length(compact) < length(data)
        lazy = certify_posteriori(input, [1]; trace=tr)
        saved = load_certificate(input, IOBuffer(encode(lazy)))
        @test saved.mode === :boundaries && all(t -> isempty(t.inside), saved.tubes)
        @test_throws ArgumentError encode(lazy; include_interior=true)
        @test encode(lazy) == encode(lazy; include_interior=false)
        check = verify_certificate(input, [1], saved)
        @test check.success && check.nodes == 5 && check.links == 3
        @test all(isequal.(check.endpoint_region, certified_region(path)))
        for (bytes, nodes) in ((data,17),(compact,5))
            cert = load_certificate(input, IOBuffer(bytes))
            result = verify_certificate(input, [1], cert)
            @test result.success && result.max_q < 1
            @test result.nodes == nodes && result.tubes == 4 && result.links == 3
            @test all(isequal.(result.endpoint_region, certified_region(path)))
            @test verify_certificate(input, [-1], cert).status === :start_mismatch
        end
        mktempdir() do dir
            file = joinpath(dir,"test.wit")
            save_certificate(path, file)
            @test verify_certificate(input, [1], file).success
            failed = certify_posteriori(input, [-1]; trace=tr)
            @test_throws ArgumentError save_certificate(failed, file)
            @test read(file) == data
        end
        wrong = problem([x^2-2], [x])
        @test verify_certificate(wrong, [1], IOBuffer(data)).status === :node_failed
        text = String(copy(data))
        for bad in (text*"extra", text[1:end-12], "",
                    replace(text, "CHT-ROUCHE 2"=>"CHT-ROUCHE 3"),
                    replace(text, "CHT-ROUCHE 2"=>"CHT-ROUCHE 1"),
                    replace(text, "T 2 "=>"T 4 "), replace(text, "N 0 1"=>"N 0 0"),
                    replace(text, "1.0e-8"=>"NaN"), replace(text, "allnodes"=>"boundaries"))
            @test_throws ArgumentError load_certificate(input, IOBuffer(bad))
            @test verify_certificate(input, [1], IOBuffer(bad)).status === :invalid_format
        end
        cert = load_certificate(input, IOBuffer(data))
        e = cert.tubes[1]
        old = only(e.radii)
        e.radii[1] = 1e-12
        @test verify_certificate(input, [1], cert).status === :containment_failed
        e.radii[1] = 3
        rejected = verify_certificate(input, [1], cert)
        @test rejected.status === :bound_failed && rejected.failed_tube == 1
        @test isempty(rejected.endpoint_region)
        e.radii[1] = old
        e.inside[1].x[1] = C(-1) # also a genuine root, but on the wrong branch
        @test verify_certificate(input, [1], cert).status === :containment_failed
        e.inside[1].x[1] = C(1)
        e.inside[1] = cert.first
        @test verify_certificate(input, [1], cert).status === :time_order
        cert = load_certificate(input, IOBuffer(compact))
        pop!(cert.tubes)
        @test verify_certificate(input, [1], cert).status === :incomplete_path
    end

    @testset "A selected cubic is recomputed, not trusted" begin
        # The cubic in (x-1)^4 cancels only after translating the last
        # variable. Bounding the two contributions separately is too loose.
        input = problem([x-1+(x-1)^4+(5//2)*t^2*(1-t)^2], [x])
        path = certify_posteriori(input, [1]; trace=trace([(0,[1]),(1,[1])]),
                                  certification_chart=:affine, max_depth=0)
        @test path.success && only(path.tubes).extra_columns == [(3,)]
        data = encode(path)
        cert = load_certificate(input, IOBuffer(data))
        selected = only(cert.tubes).extra_columns
        @test selected == Set([(3,)])
        @test verify_certificate(input, [1], cert).success
        empty!(selected)
        @test verify_certificate(input, [1], cert).status === :bound_failed
        push!(selected, (3,))
        only(cert.tubes).radii[1] = 2.0
        @test verify_certificate(input, [1], cert).status === :bound_failed
        text = String(copy(data))
        @test occursin(" 1 3\nN ", text)
        for malformed in ("-1", "1", "1 -1", "1 2", "1 5", "2 3 3", "0 3")
            bad = replace(text, " 1 3\nN "=>" $malformed\nN ")
            @test verify_certificate(input, [1], IOBuffer(bad)).status === :invalid_format
        end
    end

    @testset "Degree drop after multiplying by the inverse" begin
        a = t*(1-t)*(1+t*(1//4))
        b = t*(1-t)*(5//4-t*(1//4))
        input = problem([x-y+a*x^3, y+b*x^3], [x,y])
        # The same fixed radius passes the factorwise bound (5/6), but
        # the sum has degree two and the full Bernstein bound is 9/8.
        v1 = "CHT-ROUCHE 1 boundaries 2 1\nN 0 1 1e-8 0 0 0 0 0 0 0 0\n" *
             "T 2 0 1 1\nN 1 1 1e-8 0 0 0 0 0 0 0 0\n"
        v2 = replace(v1, "CHT-ROUCHE 1"=>"CHT-ROUCHE 2", "T 2 0 1 1"=>"T 2 0 1 1 0")
        old = verify_certificate(input, [0,0], IOBuffer(v1))
        @test old.status === :bound_failed && old.max_q ≈ 9/8
        check = verify_certificate(input, [0,0], IOBuffer(v2))
        @test check.success && check.max_q ≈ 5/6
        force_full = replace(v2, "T 2 0 1 1 0"=>"T 2 0 1 1 1 3 0")
        @test verify_certificate(input, [0,0], IOBuffer(force_full)).status === :bound_failed
        oversized = replace(v2, "T 2 0 1 1 0"=>"T 2 0 2 2 0")
        @test verify_certificate(input, [0,0], IOBuffer(oversized)).status === :bound_failed
    end

    @testset "Nonlinear branch with a split and cubic inverse" begin
        input = problem([x^2+(1+32t)*x-2], [x])
        tr = trace([(0,[1]), (1,[4/(33+sqrt(1097))])])
        result = certify_posteriori(input, [1]; trace=tr)
        @test result.ok && result.counts.splits == 1
        @test any(e -> e.g == 3, result.tubes)
        bytes = encode(result)
        check = verify_certificate(input, [1], IOBuffer(bytes))
        @test check.success && check.tubes == 2 && check.links == 1
        @test all(Nemo.overlaps.(check.endpoint_region, certified_region(result)))
        cert = load_certificate(input, IOBuffer(bytes))
        explicit = encode(result; format=:explicit, input)
        @test startswith(String(copy(explicit)), "CHT-ROUCHE 3 boundaries ")
        @test explicit == encode(cert; format=:explicit, input)
        replay = verify_certificate(input, [1], IOBuffer(explicit))
        @test replay.success && replay.tubes == 2 && replay.links == 1
        @test all(isequal.(replay.endpoint_region,check.endpoint_region))
        @test_throws ArgumentError encode(result; format=:explicit)
        @test_throws ArgumentError encode(result; format=:invalid)
        @test_throws ArgumentError encode(result; format=:explicit, input, version=1)
        @test_throws ArgumentError encode(load_certificate(input, IOBuffer(explicit)); input)
        @test all(isequal.(cert.tubes[end].right.x, CH.get_mid_vec(result.endpoint.x)))
        cert.tubes[1].right.x[1] = C(0)
        @test verify_certificate(input, [1], cert).status === :node_failed
    end

    @testset "Explicit coefficients are untrusted data" begin
        input = problem([x-1], [x])
        tr = trace([(k//8, [1]) for k in 0:8])
        result = certify_posteriori(input, [1]; trace=tr, node_policy=:eager)
        text = String(encode(result; format=:explicit, input))
        check(s) = verify_certificate(input, [1], IOBuffer(s))
        @test check(text).success && check(text).nodes == 9
        @test check(replace(text, "\nP "=>"\nQ "; count=1)).status == :invalid_format
        @test check(replace(text, "\nA "=>"\nA 1 0 "; count=1)).status == :invalid_format
        @test check(replace(text, "\nP 1 0 "=>"\nP 3 0 "; count=1)).status == :containment_failed
        @test check(replace(text, "\nA 1 0 "=>"\nA 0 0 "; count=1)).status == :bound_failed
        # A valid preconditioner need not be the inverse chosen by the generator.
        altered = replace(text, "\nA 1 0 "=>"\nA 1 -1 "; count=1)
        @test check(altered).success && check(altered).max_q ≈ 0.5
        @test verify_certificate(input, [-1], IOBuffer(text)).status == :start_mismatch
    end

    @testset "Coupled complex path and higher coefficients" begin
        input = problem([x^2-1+im*(y-1)-t, y-x], [x,y])
        f(s) = (-im + sqrt(-1+4*(1+im+s)))/2
        tr = trace([(s,[f(s),f(s)]) for s in (0.0,0.5,1.0)])
        path = certify_posteriori(input, [1,1]; trace=tr)
        @test path.success
        check = verify_certificate(input, [1,1], IOBuffer(encode(path)))
        @test check.success && check.links == length(path.links)
        v3 = verify_certificate(input, [1,1], IOBuffer(encode(path; format=:explicit,input)))
        @test v3.success && v3.links == check.links && v3.nodes == check.nodes
        @test all(Nemo.overlaps.(check.endpoint_region, certified_region(path)))

        higher = problem([x+1000x^3], [x])
        tr = trace([(0,[0]), (1,[0])])
        cert = load_certificate(higher, IOBuffer(encode(certify_posteriori(higher, [0]; trace=tr))))
        @test verify_certificate(higher, [0], cert).success
        cert.tubes[1].radii[1] = 0.1
        @test verify_certificate(higher, [0], cert).status === :bound_failed

        rational = problem([3x-1-t], [x])
        tr = trace([(0,[1/3]), (1,[2/3])])
        path = certify_posteriori(rational, [1//3]; trace=tr)
        @test verify_certificate(rational, [1//3], IOBuffer(encode(path))).success
    end
end
