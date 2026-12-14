arb_range(q,u)=((q.c3*u+q.c2)*u+q.c1)*u+q.c0+q.rem
function _direct_step(sys,t,x,v,prev,hprev,steps,A,r,unit,rational)
    cc,rr=sys.CC,sys.RR
    h=rr(first(steps)); tm=TaylorModel3
    if prev===nothing
        X=[tm(x[i],v[i],cc(0),cc(0),cc(0),h) for i in eachindex(x)]
    else
        old,w=prev
        raw=construct_hermite_predictor_tm(sys,x,old,v,w,hprev,h)
        # Choose a point polynomial (a proposal, not an enclosure of the root).
        X=[tm(x[i],v[i],get_mid(q.c2),get_mid(q.c3),cc(0),h) for (i,q) in enumerate(raw)]
    end
    T=tm(cc(t),cc(1),cc(0),cc(0),cc(0),h)
    try
        return _validate_direct_step(sys, X, T, A, cc(r), unit, h, steps, rational)
    catch err
        err isa UnresolvedDivision || rethrow()
        return nothing
    end
end
