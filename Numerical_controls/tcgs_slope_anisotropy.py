#!/usr/bin/env python3
"""V10.16. Matched spherical slopes and external-field response.

Run with Python 3 and mpmath 1.3.0:
    python3 tcgs_slope_anisotropy.py > tcgs_slope_anisotropy.txt

All inputs are dimensionless controls. No galaxy or binary data enter.
The positive source potential u produces g_int = +grad u. The external
background is excluded from all acceleration and flux ratios.
"""
import mpmath
from mpmath import mp

mp.dps = 80
D = mp.mpf
BETA = D("0.45")
FLOOR = D("1e-4")
Y0 = D("1.8")
STEP = D("1e-10")
SCALE = D("1.37")  # arbitrary positive a_* for inversion tests
GM = D("2.3")
RADIUS = D("113")  # same Euclidean radius for each angle


def fmt(x, digits=20):
    return mp.nstr(x, digits)


def check(name, err, bound):
    """Fail also for nonfinite values and when Python is run with -O."""
    if not (mp.isfinite(err) and 0 <= err < D(bound)):
        raise ArithmeticError(f"{name}: {err} fails bound {bound}")


def mu(y, delta=FLOOR, beta=BETA):
    # expm1 avoids cancellation when y is small.
    return delta - (1 - delta) * mp.expm1(-y - beta*y**3)


def local_response(y, delta):
    m = mu(y, delta)
    deriv = (1-delta)*(1+3*BETA*y**2)*mp.exp(-y-BETA*y**3)
    ell = y*deriv/m
    ratio = 1/mp.sqrt(1+ell)
    return m, ell, ratio, 1/(1+ell), ell/(1+ell)


def invert(bar, scale, law):
    """Bisection in g on the increasing branch, without using L or a slope."""
    if bar <= 0 or scale <= 0:
        raise ValueError("positive inputs required")
    lo, hi = D(0), max(bar, scale)
    for _ in range(100):
        if hi*law(hi/scale) >= bar:
            break
        hi *= 2
    else:
        raise ValueError("root not bracketed")
    for _ in range(320):
        mid = (lo+hi)/2
        if mid == lo or mid == hi:
            break
        if mid*law(mid/scale) < bar:
            lo = mid
        else:
            hi = mid
    value = (lo+hi)/2
    check("relative inversion residual", abs(value*law(value/scale)/bar-1), "1e-70")
    return value


def diff4(f, h):
    """Five-point centered stencil at zero with zero center weight."""
    return (8*(f(h)-f(-h))-(f(2*h)-f(-2*h)))/(12*h)


def slopes(y, law, h):
    # Form the evaluation point once. The perturbed roots do not keep y fixed.
    bar = SCALE*y*law(y)
    sb = diff4(lambda t: mp.log(invert(bar*mp.exp(t), SCALE, law)), h)
    ss = diff4(lambda t: mp.log(invert(bar, SCALE*mp.exp(t), law)), h)
    return sb, ss


def redshift():
    # t = Delta ln(1+z). The optional drifting beta is a chain-rule test only.
    p, q = D("0.73"), D("-0.4")
    m, ell, _, _, ss = local_response(Y0, FLOOR)
    bar = SCALE*Y0*m
    for rate in (D(0), q):
        def log_g(t):
            shape = lambda y: mu(y, FLOOR, BETA*mp.exp(rate*t))
            return mp.log(invert(bar, SCALE*mp.exp(p*t), shape))
        fd = diff4(log_g, STEP)
        explicit = rate*BETA*Y0**3*(1-m)/m
        expected = p*ss - explicit/(1+ell)
        err = abs(fd-expected)
        check("log-redshift derivative", err, "1e-38")
        print(f"  p={p}, d ln beta/dt={rate}  FD={fmt(fd)}  |error|={fmt(err, 6)}")


def unit(v):
    return v/mp.norm(v)


def flux_average(m, ell):
    """Ordinary inward flux normalized by 4*pi*GM on a Euclidean sphere."""
    if ell > 0:
        return mp.atan(mp.sqrt(ell))/(m*mp.sqrt(ell))
    if ell < 0:
        return mp.atanh(mp.sqrt(-ell))/(m*mp.sqrt(-ell))
    return 1/m


def field_test(e, v):
    """e is the external axis, v an orthogonal unit vector in a meridian."""
    m, ell, ratio, sb, ss = local_response(Y0, FLOOR)
    check("frame", abs(mp.fdot(e,v))+abs(mp.norm(e)-1)+abs(mp.norm(v)-1), "1e-70")
    A = m*(mp.eye(3)+ell*(e*e.T))
    pe = Y0*SCALE*e
    jac = mp.matrix(3, 3)
    for j in range(3):
        def flux(t):
            p = pe + t*mp.eye(3)[:, j]
            return mu(mp.norm(p)/SCALE)*p
        jac[:, j] = diff4(flux, STEP)
    jac_err = mp.norm(jac-A)
    check("FD flux Jacobian", jac_err, "1e-38")
    # The columnwise FD errors need not be symmetric. Test the full Jacobian
    # above and its symmetric part when using a Hermitian eigenvalue solver.
    eigenvalues = mp.eigsy((jac+jac.T)/2, eigvals_only=True)
    ev_err = mp.norm(eigenvalues-mp.matrix([m, m, m*(1+ell)]))
    check("FD eigenvalues", ev_err, "1e-38")
    print(f"  FD Jacobian Frobenius error={fmt(jac_err,6)}  eigenvalue error={fmt(ev_err,6)}")

    inv, amp = A**-1, GM/mp.sqrt(mp.det(A))

    def green(x):
        return amp/mp.sqrt(mp.fdot(x, inv*x))

    def grad(x):
        w = inv*x
        return -amp*w/mp.fdot(x, w)**D("1.5")

    u_err, g_err, grad_err, dominance = (D(0),)*4
    strengths = []
    for j in range(17):
        theta = mp.pi*j/16
        s, c = mp.sin(theta), mp.cos(theta)
        n, et = c*e+s*v, -s*e+c*v
        x = RADIUS*n
        den = 1+ell*s*s
        u = GM/(m*RADIUS*mp.sqrt(den))
        gr = -u/RADIUS
        gt = gr*ell*s*c/den
        g = gr*n+gt*et
        # Independently differentiate the matrix potential at the test position.
        gd = mp.matrix([mp.diff(lambda t: green(x+t*mp.eye(3)[:, k]), 0)
                        for k in range(3)])
        u_err = max(u_err, abs(u/green(x)-1))
        g_err = max(g_err, mp.norm(g-gd)/mp.norm(gd))
        grad_err = max(grad_err, mp.norm(grad(x)-gd)/mp.norm(gd))
        dominance = max(dominance, mp.norm(gd)/mp.norm(pe))
        if j in (0, 8):
            strengths.append(abs(mp.fdot(n, gd)))
    measured = strengths[1]/strengths[0]
    for name, err in [("u", u_err), ("g", g_err), ("matrix gradient", grad_err),
                      ("radial ratio", abs(measured-ratio)),
                      ("S_b", abs(sb-measured**2)), ("S_*", abs(ss+measured**2-1))]:
        check(name, err, "1e-70")
    check("external dominance on sampled directions", dominance, "1e-3")
    print(f"  max relative errors: u={fmt(u_err,6)}  vector g={fmt(g_err,6)}"
          f"  matrix gradient={fmt(grad_err,6)}")
    print(f"  measured R={fmt(measured)}  |R error|={fmt(abs(measured-ratio),6)}"
          f"  max |g_int|/|p_e|={fmt(dominance,6)}")

    # Axial symmetry and evenness reduce the Euclidean angular average to
    # t = cos(theta) in [0,1]. Integrate the actual matrix gradient, not the
    # elementary arctangent formula. The A-weighted inward flux must be unity.
    def integrand(t, weighted=False):
        n = t*e+mp.sqrt(1-t*t)*v
        g = grad(RADIUS*n)
        return -RADIUS**2*mp.fdot(n, A*g if weighted else g)/GM

    k_num = mp.quad(integrand, [0, 1])
    weighted = mp.quad(lambda t: integrand(t, True), [0, 1])
    ordinary_err = abs(k_num-flux_average(m, ell))
    weighted_err = abs(weighted-1)
    check("ordinary flux", ordinary_err, "1e-70")
    check("A-weighted flux", weighted_err, "1e-70")
    print(f"  kappa_quad={fmt(k_num)}  |kappa error|={fmt(ordinary_err,6)}"
          f"  |A-weighted flux - 1|={fmt(weighted_err,6)}")


def spherical_matching():
    """Gravitational Constitution v5, §8.8, Prop. 8.5, Eqs. (87), (89), (92)-(95).

    The paired constant physical and Newtonian backgrounds have common
    direction and magnitudes a_* y, a_* x. V(x)=y/x is set separately for
    each law. R_A and R_Q square the parallel/transverse contrast, hence
    R_A = 1/R_e**2. These are real-space, background-subtracted statistics.
    """
    print("Paired AQUAL and QUMOND backgrounds | y=1.8, x=y mu(y), R_A=1/R_e^2")
    print("  Each model has its own x. The gap is 100*(1-R_Q/R_A) percent.")
    laws = [
        ("standard y/sqrt(1+y^2)", lambda y: y/mp.sqrt(1+y*y), 1/(1+Y0**2)),
        ("beta, no floor", lambda y: mu(y, D(0)), local_response(Y0, D(0))[1]),
        ("beta, diagnostic floor", mu, local_response(Y0, FLOOR)[1]),
    ]
    for name, law, ell in laws:
        x0 = Y0*law(Y0)
        check("paired spherical inversion", abs(invert(x0, D(1), law)-Y0), "1e-70")

        def log_v(t):
            x = x0*mp.exp(t)
            return mp.log(invert(x, D(1), law)/x)

        k_fd = diff4(log_v, STEP)
        k = -ell/(1+ell)
        check("QUMOND log derivative", abs(k_fd-k), "1e-37")
        ra = 1+ell
        rq = (1+k/2)**(-2)
        rq_fd = (1+k_fd/2)**(-2)
        gap = 1-rq/ra
        check("contrast from K by FD", abs(rq_fd-rq), "1e-37")
        check("second-order contrast gap", abs(gap-(ell/(2+ell))**2), "1e-70")
        print(f"  {name}  x={fmt(x0,17)}  L={fmt(ell,17)}  K={fmt(k,17)}"
              f"  |K_FD-K|={fmt(abs(k_fd-k),6)}")
        print(f"    R_A={fmt(ra,17)}  R_Q={fmt(rq,17)}  gap={fmt(100*gap,15)}%")
        for eta in (D(0), D("0.7")):
            # Local mass law M(r)/M(r0)=(r/r0)^eta, t=ln(r/r0). At fixed
            # a_* the logarithmic radial derivatives of y and g coincide.
            def log_y(t):
                return mp.log(invert(x0*mp.exp((eta-2)*t), D(1), law))

            sg_fd = -diff4(log_y, STEP)
            sg = (2-eta)/ra
            ta_fd = sg_fd*ra-(2-eta)
            tq_fd = sg_fd*rq_fd-(2-eta)
            tq = -(2-eta)*gap
            check("spherical log slope", abs(sg_fd-sg), "1e-36")
            check("AQUAL mass-corrected residual", abs(ta_fd), "1e-36")
            check("QUMOND mass-corrected residual", abs(tq_fd-tq), "1e-36")
            print(f"    eta_M={eta}  s_g={fmt(sg,17)}  s_g(FD)*R_A={fmt(sg_fd*ra,14)}"
                  f"  |T_A(FD)|={fmt(abs(ta_fd),6)}  T_Q={fmt(tq,15)}"
                  f"  |T_Q(FD)-T_Q|={fmt(abs(tq_fd-tq),6)}")


def limits():
    # The small-y paths approach the two iterated limits. These are response
    # coefficients only. A physical far-field evaluation requires |g_int| << |p_e|.
    t = D("1e-20")
    for label, y, delta, target in [
            ("deep, no floor", t, D(0), D(1)),
            ("fixed floor", t, FLOOR, D(0)),
            ("floor/y -> 0", t, t*t, D(1)),
            ("y/floor -> 0", t*t, t, D(0)),
            ("high, no floor", D(6), D(0), D(0)),
            ("high, fixed floor", D(6), FLOOR, D(0))]:
        m, ell, ratio, sb, ss = local_response(y, delta)
        errors = [abs(ell-target), abs(ratio-1/mp.sqrt(1+target)),
                  abs(sb-1/(1+target)), abs(ss-target/(1+target))]
        if y > 1:
            errors.append(abs(m-1))
        else:
            errors.append(abs(m/(delta+(1-delta)*y)-1))
        check(label, max(errors), "1e-14")
        print(f"  {label:18} y={fmt(y,3)}  delta={fmt(delta,3)}"
              f"  L={fmt(ell,9)}  R={fmt(ratio,10)}  max error={fmt(max(errors),5)}")


def main():
    print("V10.16 | Matched spherical slopes and external-field response")
    print(f"mpmath {mpmath.__version__}  decimal working precision={mp.dps}")
    print(f"beta={BETA}  diagnostic delta={FLOOR}  primary delta=0")
    print("All comparisons below use unrounded numbers. Errors are absolute unless specified.")
    print("Diagnostic at fixed total y_e, distinct from a Newtonian-reference proxy")
    m, ell, ratio, sb, ss = local_response(Y0, FLOOR)
    names = ["mu_e", "L_e", "R_e", "S_b", "S_*", "kappa(A_e)"]
    targets = ["0.9880198002", "0.1172920513", "0.9460555666",
               "0.8950211351", "0.1049788649", "0.9751250008"]
    for name, value, target in zip(names, [m, ell, ratio, sb, ss, flux_average(m,ell)], targets):
        err = abs(value-D(target))
        check(name+" vs 10-place value", err, "5e-11")
        print(f"  {name:10} {fmt(value,25):28}  |difference from rounded target|={fmt(err,6)}")
    print("Primary and regularized controls (no Galactic calibration)")
    for delta in [D(0), FLOOR]:
        law = lambda y: mu(y, delta)
        yp = invert(Y0, D(1), law)
        for y in [Y0, yp]:
            m, ell, ratio, sb, ss = local_response(y, delta)
            print(f"  delta={delta}  y={fmt(y,16)}  y mu(y)={fmt(y*m,16)}"
                  f"  L={fmt(ell,14)}  R={fmt(ratio,14)}  S_b={fmt(sb,14)}  S_*={fmt(ss,14)}")
    print("Log slopes by bisection and fourth-order centered differences")
    print(f"  fixed base scale={SCALE}  h={STEP}  grid y=0.01,0.5,1,1.8,3")
    for h in [STEP, STEP/2]:
        errors_b, errors_s = [], []
        for delta in [D(0), FLOOR]:
            for y in map(D, ["0.01","0.5","1","1.8","3"]):
                m, ell, ratio, sb, ss = local_response(y, delta)
                fb, fs = slopes(y, lambda v: mu(v,delta), h)
                errors_b.append(abs(fb-sb))
                errors_s.append(abs(fs-ss))
                if delta == FLOOR and y == Y0:
                    print(f"  fixture h={h}  FD_b={fmt(fb)}  FD_*={fmt(fs)}"
                          f"  errors=({fmt(errors_b[-1],6)}, {fmt(errors_s[-1],6)})")
        check("slopes", max(errors_b+errors_s), "1e-37")
        print(f"  10 cases h={h}  max |S_b error|={fmt(max(errors_b),6)}"
              f"  max |S_* error|={fmt(max(errors_s),6)}")
    print("Decreasing test law 1/(1+y) at y=1 (elliptic, mu'<0)")
    fb, fs = slopes(D(1), lambda y: 1/(1+y), STEP)
    check("decreasing test", abs(fb-2)+abs(fs+1), "1e-37")
    # Here mu(1)=1/2 and L(1)=-1/2, with e along the third coordinate.
    inv = mp.diag([2, 2, 4])
    r_dec = mp.sqrt(inv[2,2]/inv[0,0])
    check("decreasing radial ratio", abs(fb-r_dec**2)+abs(fs+r_dec**2-1), "1e-37")
    print(f"  FD_b={fmt(fb)}  FD_*={fmt(fs)}  R=sqrt(2)>1")
    print("Conditional log-redshift slope at fixed baryonic acceleration")
    redshift()
    spherical_matching()
    print(f"Matrix and angular Green functions  GM={GM}  r={RADIUS}  theta=j*pi/16, 0<=j<=16")
    print("External axis (0,0,-1)")
    field_test(mp.matrix([0,0,-1]), mp.matrix([1,0,0]))
    print("Rotated external axis (2,-3,5)/sqrt(38)")
    field_test(unit(mp.matrix([2,-3,5])), unit(mp.matrix([3,2,0])))
    print("Limit checks for the tangent, with no finite-radius continuation to p_e=0")
    print("  max error covers L, R, S_b, S_* and mu (relative to its leading form at small y)")
    limits()
    print("PASS | Scalar, matched AQUAL/QUMOND, tangent, rotation, flux, chain-rule and limit checks")


if __name__ == "__main__":
    main()
