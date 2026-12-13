using Test
using .Reuse: Tail4, value, UnresolvedDivision, reject_unresolved
@testset "Tail4 rational scalar" begin
 for bits in (53,256)
    C=AcbField(bits); R=ArbField(bits)
    d=C(R("0.125 +/- 0.125"))
    x=Tail4(C.((0,1,0,0,0)),d)
    f=1/(1+x+x^4)
    g=(2-x)^(-2)
    z=(2+x^2+3x^5)/(2-x)
    for s in (0:1//64:1//4)
        q=C(Nemo.QQ(s))
        @test Nemo.contains(real(value(f,q)),Nemo.QQ(1//1/(1+s+s^4)))
        @test Nemo.contains(real(value(g,q)),Nemo.QQ((2-s)^(-2)))
        @test Nemo.contains(real(value(z,q)),Nemo.QQ((2+s^2+3s^5)/(2-s)))
    end
    @test_throws UnresolvedDivision inv(1-8x)
    @test_throws UnresolvedDivision 1/x
    @test isnothing(reject_unresolved(t->inv(1-8t))(x))
 end
end
