const V3=SVector{3,Float64}
const V4=SVector{4,Float64} # px,py,pz,E; GeV
const MD=mD⁰;
const MPI=mπ⁺;
const MK=0.493677
const MASSES=(MK, MPI, MK, MPI, MPI)
const CHARGES=(-1.0, 1.0, -1.0, 1.0, 1.0)
const NAMES=("k1", "pi1", "k2", "pi2", "bach")
p3(v)=V3(v[1], v[2], v[3])
mass(v)=sqrt(max(0.0, v[4]^2-sum(abs2, p3(v))))
pt(v)=hypot(v[1], v[2]);
eta(v)=asinh(v[3]/max(pt(v), 1e-15))
p4(p, m)=V4(p..., sqrt(sum(abs2, p)+m*m))
function boost(v, b)
    b2=sum(abs2, b);
    b2<1e-30 && return v
    g=1/sqrt(1-b2);
    bp=dot(b, p3(v))
    V4((p3(v)+((g-1)*bp/b2+g*v[4])*b)..., g*(v[4]+bp))
end
function boostto(v, parent, M)
    b=p3(parent)/parent[4];
    g=parent[4]/M;
    bp=dot(b, p3(v))
    V4((p3(v)+(g*g/(g+1)*bp+g*v[4])*b)..., g*(v[4]+bp))
end
function direction(rng)
    z=2rand(rng)-1;
    a=2π*rand(rng);
    r=sqrt(1-z*z)
    V3(r*cos(a), r*sin(a), z)
end
function twobody(rng, parent, m1, m2)
    M=mass(parent);
    k=sqrt(max(0.0, (M^2-(m1+m2)^2)*(M^2-(m1-m2)^2)))/(2M)
    p=k*direction(rng);
    b=p3(parent)/parent[4]
    boostto(p4(p, m1), parent, M), boostto(p4(-p, m2), parent, M)
end
function bounds(s, M; pion_mass=MPI)
    MPI=pion_mass
    a=MPI^2+MD^2+(s+MPI^2-MD^2)*(M^2-s-MD^2)/(2s)
    h=sqrt(max(0.0, X2DDpi.λ(s, MPI^2, MD^2)*X2DDpi.λ(M^2, s, MD^2)))/(2s)
    a-h, a+h
end
function spdf(s, lo, hi; resonance_mass=mDˣ⁺, resonance_width=ΓDˣ⁺)
    c=resonance_mass^2;
    w=resonance_mass*resonance_width
    norm=atan((hi-c)/w)-atan((lo-c)/w)
    0.2/(hi-lo)+0.8*w/((s-c)^2+w*w)/norm
end
function dalitz(rng, M, ch, rho; pion_mass=MPI, resonance_mass=mDˣ⁺, resonance_width=ΓDˣ⁺)
    MPI=pion_mass
    lo=(MPI+MD)^2;
    hi=(M-MD)^2;
    c=resonance_mass^2;
    w=resonance_mass*resonance_width
    s=rand(rng)<0.2 ? lo+rand(rng)*(hi-lo) :
      c+w*tan(atan((lo-c)/w)+rand(rng)*(atan((hi-c)/w)-atan((lo-c)/w)))
    l, h=bounds(s, M; pion_mass);
    t=l+rand(rng)*(h-l)
    if rand(rng)<0.5
        ;
        s, t=t, s;
    end
    l1, h1=bounds(s, M; pion_mass);
    l2, h2=bounds(t, M; pion_mass)
    q=0.5*(spdf(s, lo, hi; resonance_mass, resonance_width)/(h1-l1)+spdf(t, lo, hi; resonance_mass, resonance_width)/(h2-l2))
    me=real(X2DDpi.decay_matrix_element_squared(ch, M*M, s, t))
    @assert me>=-1e-8
    # rho = integral |M|² ds dt / (128 pi³ M²), same convention as xDDPhaseSpace.
    weight=max(me, 0.0)/(q*rho*128π^3*M*M)
    # Reconstruct in parent rest frame, then isotropically rotate the decay plane.
    E2=(M*M+MD*MD-t)/(2M);
    E3=(M*M+MD*MD-s)/(2M)
    k2=sqrt(max(0.0, E2*E2-MD*MD));
    k3=sqrt(max(0.0, E3*E3-MD*MD))
    s23=M*M+MPI*MPI+2MD*MD-s-t
    z=clamp((E2*E3-(s23-2MD*MD)/2)/(k2*k3), -1.0, 1.0)
    n=direction(rng);
    axis=abs(n[3])<0.9 ? V3(0, 0, 1) : V3(1, 0, 0)
    a=normalize(cross(n, axis));
    b=cross(n, a);
    phi=2π*rand(rng)
    p2=k2*n;
    p3v=k3*(z*n+sqrt(1-z*z)*(cos(phi)*a+sin(phi)*b))
    D1=p4(p2, MD);
    D2=p4(p3v, MD);
    pion=p4(-p2-p3v, MPI)
    D1, D2, pion, weight, s, t
end
function production(rng, M, c)
    p0=c["p0"];
    n=c["n"];
    normpt=1-(1+(get(c, "pt_max", 40.0)/p0)^2)^(1-n);
    pT=p0*sqrt((1-rand(rng)*normpt)^(-1/(n-1))-1)
    y=c["y_min"]+rand(rng)*(c["y_max"]-c["y_min"]);
    phi=2π*rand(rng)
    mt=hypot(M, pT);
    parent=V4(pT*cos(phi), pT*sin(phi), mt*sinh(y), mt*cosh(y))
    pdf=2(n-1)*pT/p0^2*(1+(pT/p0)^2)^(-n)/(c["y_max"]-c["y_min"])/(2π)/normpt
    parent, pT, y, phi, pdf
end
