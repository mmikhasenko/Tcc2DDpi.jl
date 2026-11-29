function params(v, q)
    p=norm(p3(v));
    V3(q/p, v[1]/v[3], v[2]/v[3])
end
function sigmas(u, c)
    p=1/abs(u[1]);
    sc=c["scale"]
    V3(
        sc*c["momentum_scale"]*hypot(c["relative_p_low"], c["relative_p_slope"]*p)/p,
        sc*c["x_scale"]*hypot(c["slope_floor_x"], c["scattering"]/p),
        sc*c["y_scale"]*hypot(c["slope_floor_y"], c["scattering"]/p),
    )
end
function cart(u, signz)
    p=1/abs(u[1]);
    d=V3(u[2], u[3], 1.0);
    signz*p*d/norm(d)
end
function jacobian(u, signz)
    p=1/abs(u[1]);
    d=V3(u[2], u[3], 1.0);
    r=norm(d)
    hcat(
        -cart(u, signz)/u[1],
        signz*p*(V3(1, 0, 0)/r-d*u[2]/r^3),
        signz*p*(V3(0, 1, 0)/r-d*u[3]/r^3),
    )
end
function smear(rng, v, q, m, c)
    u=params(v, q);
    st=sigmas(u, c);
    z=V3(randn(rng), randn(rng), randn(rng));
    um=u+st .* z
    sz=sign(v[3]);
    pm=cart(um, sz);
    sm=sigmas(um, c);
    J=jacobian(um, sz)
    C=J*Diagonal(sm .^ 2)*J'
    # Slopes are ill-conditioned near pz=0, outside forward acceptance.
    # A roundoff-level diagonal floor makes stored Cartesian covariance robustly SPD.
    floor=64eps(Float64)*tr(C);
    mine=eigmin(Symmetric(C))
    regularization=max(0.0, floor-mine);
    C=C+regularization*I
    p4(pm, m), C, z, um, sm, regularization
end
function constraint(x)
    a=p4(V3(x[1:3]), MK);
    b=p4(V3(x[4:6]), MPI);
    v=a+b;
    m=mass(v)
    g=vcat((v[4]*p3(a)/a[4]-p3(v))/m, (v[4]*p3(b)/b[4]-p3(v))/m)
    m-MD, g
end
function fit(a, b, Ca, Cb)
    x0=vcat(p3(a), p3(b));
    x=copy(x0);
    C=zeros(6, 6);
    C[1:3, 1:3]=Ca;
    C[4:6, 4:6]=Cb
    ok=false;
    iterations=0
    for j = 1:30
        f, g=constraint(x);
        cg=C*g
        xn=x0-cg*((f+dot(g, x0-x))/dot(g, cg))
        iterations=j
        if abs(constraint(xn)[1])<1e-8 && norm(xn-x)<1e-7
            ;
            x=xn;
            ok=true;
            break;
        end
        x=xn
    end
    delta=x-x0;
    chi=dot(delta, C\delta)
    p4(V3(x[1:3]), MK), p4(V3(x[4:6]), MPI), ok, chi, iterations, abs(constraint(x)[1])
end
