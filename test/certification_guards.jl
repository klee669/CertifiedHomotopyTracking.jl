@testset "Certification guards" begin
    CH = CertifiedHomotopyTracking
    @variables x t p
    C = AcbField(256)
    @testset "Node refinement separates corrections and radius proposals" begin
        # The two roots are 2^-72 apart. An absolute starting radius of
        # 1e-8 needs more than 48 successive halvings, even at the exact root.
        H = compile_homotopy([x + big(2)^72*x^2], [x], t)
        plan = TubePlan(PolynomialInput(H, C))
        sys = plan.node_system
        y = [C(0)]
        a = CH._tube_node(plan, big(0)//1, y)
        @test !isnothing(a)
        @test 0 < a.radius < 2.0^-72
        @test first(CH.krawczyk_test(sys, a.x, C(0), sys.RR(a.radius), a.A; rho=0.125))

        # A limited budget must still validate its last proposed radius.
        F = compile_homotopy([x + 2^24*x^2], [x], t)
        s = TubePlan(PolynomialInput(F, C)).node_system
        v = [C(1e-10)]
        A = CH._tube_inverse(evaluate_Jac(s,v,C(0)), C)
        state = (; y=v, A, t=C(0), Hy=evaluate_H(s,v,C(0)))
        function trial(newton, shrinks)
            CH._refine_moore_box(s, state, s.RR(1e-8); rho=0.125, max_radius=1e-8,
                inverse=CH._tube_inverse, node_budget=(;newton, shrinks))
        end
        @test !last(trial(0, 8))
        @test !last(trial(8, 0))
        @test !last(trial(1, 1))
        @test last(trial(1, 2))
    end

    @testset "Complex components are enclosed separately" begin
        # Do not form a ComplexF64 literal before the input reaches CHT.
        K = 2^53 + 1
        eq = Complex{Num}(x-K, Num(-0.5))
        input = PolynomialInput(compile_homotopy([eq],[x],t), C)
        exact = C(K, 0.5)
        rounded = C(2.0^53, 0.5)
        @test only(evaluate_H(input.system, [rounded], C(0))) == -1
        @test iszero(only(evaluate_H(input.system, [exact], C(0))))
        tr(z) = (;success=true, trace=[(;t=k, x=[z]) for k in 0:1])
        for optimize_nodes in (false,true)
            plan = TubePlan(input; optimize_nodes)
            wrong = certify_posteriori(plan,[rounded];trace=tr(rounded),chart=:affine)
            @test !wrong.success
            path = certify_posteriori(plan,[exact];trace=tr(exact),chart=:affine)
            @test path.success
            io = IOBuffer()
            save_certificate(path,io)
            @test verify_certificate(input,[exact],seekstart(io)).success
            @test !verify_certificate(input,[rounded],seekstart(io)).success
        end

        f = Complex{Num}(x - 1//3, Num(-0.5))
        q = PolynomialInput(compile_homotopy([f], [x], t), C)
        z = only(evaluate_H(q.system, [C(0)], C(0)))
        @test Nemo.contains(real(z), -1//3)
        @test imag(z) == imag(C(0, -0.5))
        @test Nemo.contains(real(only(c for (_,_,e,c) in q.terms if e == (0,))), -1//3)

        # Expanding the square in Float64 before ball evaluation loses 1.
        a = 100000001.0
        sq = Complex{Num}((x-a)^2, t)
        cp = compile_edge_homotopy([sq], [x], [t])
        sys = make_edge_system(cp,[C(0)],[C(1)])
        @test iszero(only(evaluate_H(sys,[C(a)],C(0))))
    end

    @testset "Conservative node optimizer" begin
        create = Symbolics.SymbolicUtils.Code.create_array
        item = Expr(:call, *, Expr(:call, +, :x, :y), :z)
        array = Expr(:call, create, :(typeof(input)), nothing, :(Val{1}()),
                     :(Val{$((1,))}()), item)
        @test !isequal(CH._node_expression(array), array)
        # Exercise the newer codegen even when testing with the pinned manifest.
        power = Expr(:call, Base.literal_pow, ^, :x, Expr(:call, Val, 6))
        literal = copy(array)
        literal.args[6] = Expr(:call, +, power, power)
        shared = CH._node_expression(literal).args[6]
        @test Meta.isexpr(shared.args[2], :(=)) &&
            isequal(shared.args[2].args[2], power) && shared.args[2].args[1] === shared.args[3]
        for (slot, replacement) in ((1,GlobalRef(Main,:create_array)),
                                    (3,Int), (4,:(Val{2}())), (5,:(Val{$((2,))}())),
                                    (6,Expr(:call,GlobalRef(Main,:*),item,:z)),
                                    (6,Expr(:call,*,item,:(unknown()))),
                                    (6,Expr(:call,Base.literal_pow,*,item,Expr(:call,Val,6))),
                                    (6,Expr(:call,Base.literal_pow,^,item,Expr(:call,Val,:n))),
                                    (6,Expr(:call,Base.literal_pow,^,:(unknown()),Expr(:call,Val,6))))
            bad = copy(array)
            bad.args[slot] = replacement
            @test CH._node_expression(bad) === bad
        end
    end

    @testset "Only strict Krawczyk enclosures certify" begin
        sys = PolynomialInput(compile_homotopy([x-3//2],[x],t),C).system
        a = [C(0)]
        A = compute_preconditioner(sys,a,C(0))
        @test !first(krawczyk_test(sys,a,C(0),1;rho=1))
        @test first(krawczyk_test(sys,a,C(0),2;rho=1))
        for bad in (0, -1, Inf, NaN, nextfloat(1.0))
            @test_throws ArgumentError krawczyk_test(sys,a,C(0),1;rho=bad)
            @test_throws ArgumentError krawczyk_test(sys,a,C(0),1,A;rho=bad)
            @test_throws ArgumentError refine_moore_box(sys,a,C(0),1,A;tau=bad)
        end
        for bad in (0,-1,Inf,NaN)
            @test_throws ArgumentError krawczyk_test(sys,a,C(0),bad)
        end
        cub = PolynomialInput(compile_homotopy([x^3-x],[x],t),C).system
        left, right = [C(-1)], [C(1)]
        @test first(CH.same_root_krawczyk(cub,left,right)) === :unknown
        @test first(CH.same_root_krawczyk(cub,left,left;inflate=1)) === :same
        @test_throws ArgumentError CH.same_root_krawczyk(cub,left,right;inflate=1/8)
        @test_throws ArgumentError CH.same_root_krawczyk(cub,left,right;rho=2)
        @test_throws ArgumentError CH.same_root_krawczyk(cub,left,right;min_radius=0)
    end

    @testset "Graph entries are not transport proofs" begin
        cp = compile_edge_homotopy([x-p], [x], [p])
        vs = [vertex([1]),vertex([2])]
        e = edge(vs...)
        push!(e.correspondence12, (1,1))
        @test_throws ArgumentError solve_monodromy(cp,vs,[e];max_roots=1)
        push!(e.correspondence21, (1,1))
        @test_throws ArgumentError solve_monodromy(cp,vs,[e];max_roots=1)
        @test isempty(vs[1].solutions) && isempty(vs[2].solutions)
        @test e.correspondence12 == e.correspondence21 == [(1,1)]
        foreign = edge(vs[1],vertex([2]))
        @test_throws ArgumentError solve_monodromy(cp,vs,[foreign];max_roots=1)
        a, b = edge(vs...), edge(vs...)
        b.correspondence12 = a.correspondence21
        @test_throws ArgumentError solve_monodromy(cp,vs,[a,b];max_roots=1)
        a.correspondence12 = a.correspondence21
        @test_throws ArgumentError solve_monodromy(cp,vs,[a];max_roots=1)
        seeded = [vertex([1],[1]),vertex([2],[2])]
        old = edge(seeded...)
        push!(old.correspondence12,(1,1))
        push!(old.correspondence21,(1,1))
        @test_throws ArgumentError solve_monodromy(cp,seeded,[old];max_roots=1)
        fresh = solve_monodromy(cp,seeded,[edge(seeded...)];max_roots=1,method=:direct)
        @test fresh.success && fresh.diagnostics.total_attempted_paths == 1
    end
end
