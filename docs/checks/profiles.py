# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Test the twelve continuum profiles at 60 decimal digits. Run with Python 3 and mpmath."""

import random
import mpmath as mp

mp.mp.dps = 60

rng = random.Random(20261223)


def rand_pts(xmin, xmax, tmin, tmax, count=10):
    pts = []
    for _ in range(count):
        x = mp.mpf(str(rng.uniform(xmin, xmax)))
        t = mp.mpf(str(rng.uniform(tmin, tmax)))
        pts.append((x, t))
    return pts


def centered(x, L):
    # Matches Julia centred(x, L) = x - L * round(x / L)
    return x - L * mp.nint(x / L)


def quarter_period_m_half():
    # Matches Julia quarter_period(T): K(m=1/2) via AGM
    a = mp.mpf(1)
    b = mp.sqrt(mp.mpf(1) / 2)
    while a - b > mp.mpf("1e-55"):
        a, b = (a + b) / 2, mp.sqrt(a * b)
    return mp.pi / (a + b)


K_HALF = quarter_period_m_half()


def cn2_series(z, K=K_HALF):
    # Matches Julia cn²(z, K) Fourier series for m = 1/2
    q = mp.exp(-mp.pi)
    h = mp.pi / K
    y = h / (2 * K)
    y_z = mp.mpf(0)
    j = 1
    power = q
    while j * j * power > mp.mpf("1e-55"):
        amp = 4 * h * h * j * power / (1 - power * power)
        y += amp * mp.cos(j * h * z)
        y_z -= j * h * amp * mp.sin(j * h * z)
        j += 1
        power *= q
    return y, y_z, 1 - 3 * y * y


def cn2_val(z):
    return cn2_series(z)[0]


# Check cn2_series against mpmath.ellipfun('cn', z, 0.5)^2 first
cn2_check = max(
    abs(cn2_val(mp.mpf(str(z))) - mp.ellipfun("cn", mp.mpf(str(z)), mp.mpf("0.5")) ** 2)
    for z in [-2.3, -0.7, 0.0, 0.8, 1.9]
)
print(f"cn^2 Fourier series vs mpmath.ellipfun('cn', z, 1/2)^2 max diff: {mp.nstr(cn2_check, 6)}")


def d_t(f, x, t, n=1):
    return mp.diff(lambda s: f(x, s), t, n)


def d_x(f, x, t, n=1):
    return mp.diff(lambda s: f(s, t), x, n)



# 1. :linear
# η_t = k tanh(k d) ψ, ψ_t = -g η
def check_linear():
    d = mp.mpf(2)
    g = mp.mpf(981) / 100
    a = mp.mpf(1) / 10
    L = 2 * mp.pi
    kappa = mp.mpf(2)  # k[3] on periodic_grid(2pi, n) = 2pi/L * 2 = 2
    omega = mp.sqrt(g * kappa * mp.tanh(kappa * d))

    eta = lambda x, t: a * mp.cos(kappa * x - omega * t)
    psi = lambda x, t: (a * g / omega) * mp.sin(kappa * x - omega * t)

    max_res = mp.mpf(0)
    for x, t in rand_pts(-float(L) / 2, float(L) / 2, 0.0, 10.0):
        # For monochromatic wave of wavenumber kappa, |∂x| tanh(|∂x| d) acts as kappa * tanh(kappa * d)
        r1 = abs(d_t(eta, x, t, 1) - kappa * mp.tanh(kappa * d) * psi(x, t))
        r2 = abs(d_t(psi, x, t, 1) + g * eta(x, t))
        max_res = max(max_res, r1, r2)
    return max_res


# 2. :soliton
# i ψ_t + (1/2) ψ_xx + |ψ|^2 ψ = 0
def check_soliton():
    a = mp.mpf(1)
    v = mp.mpf(1) / 2
    L = 24 * mp.pi

    def psi(x, t):
        xi = centered(x - v * t, L)
        return a * mp.sech(a * xi) * mp.exp(1j * (v * xi + (a * a + v * v) * t / 2))

    # Leave a unit margin from the moving seam.
    max_res = mp.mpf(0)
    pts = []
    while len(pts) < 10:
        x = mp.mpf(str(rng.uniform(-35.0, 35.0)))
        t = mp.mpf(str(rng.uniform(0.0, 10.0)))
        if abs(abs(centered(x - v * t, L)) - L / 2) > 1.0:
            pts.append((x, t))
    for x, t in pts:
        u = psi(x, t)
        r = abs(1j * d_t(psi, x, t, 1) + d_x(psi, x, t, 2) / 2 + (abs(u) ** 2) * u)
        max_res = max(max_res, r)
    # The value at the seam measures the size of the tail.
    tail = abs(a * mp.sech(a * L / 2))
    print(f"  :soliton periodic seam amplitude sech(12*pi) = {mp.nstr(tail, 4)}")
    return max_res


# 3. :bound_state
# i ψ_t + (1/2) ψ_xx + |ψ|^2 ψ = 0
def check_bound_state():
    def psi(x, t):
        # The scaled formula avoids large hyperbolic functions.
        e = mp.exp(-abs(x))
        num = 4 * mp.exp(1j * t / 2) * (e + e ** 7 + 3 * mp.exp(4j * t) * (e ** 3 + e ** 5))
        den = 1 + e ** 8 + 4 * (e ** 2 + e ** 6) + 6 * (e ** 4) * mp.cos(4 * t)
        return num / den

    # Sample both sides away from the cusp of the auxiliary function abs(x).
    pts = []
    while len(pts) < 10:
        x = mp.mpf(str(rng.uniform(-10.0, 10.0)))
        t = mp.mpf(str(rng.uniform(0.0, float(mp.pi) / 2)))
        if abs(x) > 0.2:
            pts.append((x, t))
    max_res = mp.mpf(0)
    for x, t in pts:
        u = psi(x, t)
        r = abs(1j * d_t(psi, x, t, 1) + d_x(psi, x, t, 2) / 2 + (abs(u) ** 2) * u)
        max_res = max(max_res, r)
    # Report the tail at the boundary.
    seam_val = abs(psi(mp.mpf(32), mp.mpf(0)))
    print(f"  :bound_state boundary value at x=32, t=0: {mp.nstr(seam_val, 4)}")
    return max_res


# 4. :breather
# i ψ_t + (1/2) ψ_xx + |ψ|^2 ψ = 0
def check_breather():
    kappa = mp.sqrt(2)
    L = 2 * mp.pi / kappa

    def psi(x, t):
        c = mp.cos(kappa * x) * mp.sech(t) / kappa
        return mp.exp(1j * t) * (c + 1j * mp.tanh(t)) / (1 - c)

    max_res = mp.mpf(0)
    for x, t in rand_pts(-float(L) / 2, float(L) / 2, 0.0, 5.0):
        u = psi(x, t)
        r = abs(1j * d_t(psi, x, t, 1) + d_x(psi, x, t, 2) / 2 + (abs(u) ** 2) * u)
        max_res = max(max_res, r)
    return max_res


# 5. :plane_wave (MMT)
# i ψ_t = |∂x|^(1/2) ψ + |∂x|^(-1/4)(|φ|^2 φ), φ = |∂x|^(-1/4) ψ
def check_plane_wave():
    kappa = mp.mpf(2)
    A = mp.mpf(3) / 4
    omega = mp.sqrt(kappa) + A * A / kappa

    def psi(x, t):
        return A * mp.exp(1j * (kappa * x - omega * t))

    max_res = mp.mpf(0)
    for x, t in rand_pts(-float(mp.pi), float(mp.pi), 0.0, 10.0):
        u = psi(x, t)
        phi = kappa ** (-mp.mpf(1) / 4) * u
        # Constant modulus leaves the cubic at the original wavenumber.
        rhs = mp.sqrt(kappa) * u + kappa ** (-mp.mpf(1) / 4) * (abs(phi) ** 2) * phi
        r = abs(1j * d_t(psi, x, t, 1) - rhs)
        max_res = max(max_res, r)
    return max_res


# 6 & 7. :viscous_bore (U=0) and :carried_bore (U=1)
# u_t + u u_x = ν u_xx
def check_bore(U_val):
    nu = mp.mpf(1) / 20
    A = mp.mpf(99) / 100
    kappa = mp.mpf(1)
    U = mp.mpf(U_val)

    def u_fn(x, t):
        b = A * mp.exp(-nu * kappa * kappa * t)
        s = mp.sin(kappa * (x - U * t))
        c = mp.cos(kappa * (x - U * t))
        return U + 2 * nu * kappa * b * s / (1 + b * c)

    max_res = mp.mpf(0)
    for x, t in rand_pts(-float(mp.pi), float(mp.pi), 0.0, 5.0):
        u = u_fn(x, t)
        r = abs(d_t(u_fn, x, t, 1) + u * d_x(u_fn, x, t, 1) - nu * d_x(u_fn, x, t, 2))
        max_res = max(max_res, r)
    return max_res


# 8 & 9. :cnoidal (c=1) and :steady_train (c=0)
# u_t + 6 u u_x + u_xxx = 0
def check_kdv_train(c_val):
    c = mp.mpf(c_val)
    L = 2 * K_HALF

    def u_fn(x, t):
        return c / 6 + cn2_val(x - c * t)

    max_res = mp.mpf(0)
    for x, t in rand_pts(-float(L) / 2, float(L) / 2, 0.0, 5.0):
        u = u_fn(x, t)
        r = abs(d_t(u_fn, x, t, 1) + 6 * u * d_x(u_fn, x, t, 1) + d_x(u_fn, x, t, 3))
        max_res = max(max_res, r)
    return max_res


# 10. :overtaking
# u_t + 6 u u_x + u_xxx = 0
def check_overtaking():
    k1 = mp.mpf(1)
    k2 = mp.mpf(1) / 2
    meeting = mp.mpf(2)
    shift = mp.log((k1 + k2) / (k1 - k2))

    def u_fn(x, t):
        s = t - meeting
        l = 2 * k1 * (x - 4 * k1 * k1 * s) + shift
        r = 2 * k2 * (x - 4 * k2 * k2 * s) + shift
        m = max(l, mp.mpf(0)) + max(r, mp.mpf(0))
        A = mp.exp(-m)
        B = mp.exp(l - m)
        C = mp.exp(r - m)
        D = ((k1 - k2) / (k1 + k2)) ** 2 * mp.exp(l + r - m)
        return (
            8
            * (
                k1 * k1 * (A * B + C * D)
                + k2 * k2 * (A * C + B * D)
                + (k1 + k2) ** 2 * A * D
                + (k1 - k2) ** 2 * B * C
            )
            / (A + B + C + D) ** 2
        )

    # The common exponential scale cancels in the ratio.
    max_res = mp.mpf(0)
    for x, t in rand_pts(-20.0, 20.0, 0.0, 4.0):
        u = u_fn(x, t)
        r = abs(d_t(u_fn, x, t, 1) + 6 * u * d_x(u_fn, x, t, 1) + d_x(u_fn, x, t, 3))
        max_res = max(max_res, r)
    # Also check exact tau = 1 + e^l + e^r + ((k1-k2)/(k1+k2))^2 e^(l+r) identity
    tau_diff = max(
        abs(
            u_fn(x, t)
            - 2
            * mp.diff(
                lambda z: mp.log(
                    1
                    + mp.exp(2 * k1 * (z - 4 * k1 * k1 * (t - meeting)) + shift)
                    + mp.exp(2 * k2 * (z - 4 * k2 * k2 * (t - meeting)) + shift)
                    + ((k1 - k2) / (k1 + k2)) ** 2
                    * mp.exp(
                        2 * k1 * (z - 4 * k1 * k1 * (t - meeting))
                        + 2 * k2 * (z - 4 * k2 * k2 * (t - meeting))
                        + 2 * shift
                    )
                ),
                x,
                2,
            )
        )
        for x, t in rand_pts(-10.0, 10.0, 0.0, 4.0, 3)
    )
    print(f"  :overtaking vs 2*(log tau)_xx max diff: {mp.nstr(tau_diff, 4)}")
    return max_res


# 11. :serre_solitary
# H_t + (H u)_x = 0, G_t + (u G + g H^2 / 2 - 2 H^3 u_x^2 / 3)_x = 0, G = H u - (H^3 u_x)_x / 3
def check_serre_solitary():
    d = mp.mpf(1)
    g = mp.mpf(1)
    a = mp.mpf(1) / 4
    L = mp.mpf(96)
    c = mp.sqrt(g * (d + a))
    kappa = mp.sqrt(3 * a / (d + a)) / d

    def eta_fn(x, t):
        xi = kappa * centered(x - c * t, L) / 2
        return a * mp.sech(xi) ** 2

    def G_prog(x, t):
        xi = kappa * centered(x - c * t, L) / 2
        eta = a * mp.sech(xi) ** 2
        eta_x = -kappa * eta * mp.tanh(xi)
        eta_xx = kappa * kappa * eta * (1 - 3 * eta / (2 * a))
        return c * eta - c * d * (eta_x * eta_x + (d + eta) * eta_xx) / 3

    def H_fn(x, t):
        return d + eta_fn(x, t)

    def u_fn(x, t):
        return c * (1 - d / H_fn(x, t))

    def G_def(x, t):
        H = H_fn(x, t)
        u = u_fn(x, t)
        # (H^3 u_x)_x / 3
        term = mp.diff(lambda s: H_fn(s, t) ** 3 * d_x(u_fn, s, t, 1), x, 1)
        return H * u - term / 3

    def flux_G(x, t):
        H = H_fn(x, t)
        u = u_fn(x, t)
        u_x = d_x(u_fn, x, t, 1)
        return u * G_prog(x, t) + g * H * H / 2 - 2 * (H ** 3) * (u_x ** 2) / 3

    pts = []
    while len(pts) < 10:
        x = mp.mpf(str(rng.uniform(-30.0, 30.0)))
        t = mp.mpf(str(rng.uniform(0.0, 10.0)))
        if abs(abs(centered(x - c * t, L)) - L / 2) > 2.0:
            pts.append((x, t))

    max_res = mp.mpf(0)
    for x, t in pts:
        r_mass = abs(d_t(H_fn, x, t, 1) + mp.diff(lambda s: H_fn(s, t) * u_fn(s, t), x, 1))
        r_Gdef = abs(G_prog(x, t) - G_def(x, t))
        r_mom = abs(d_t(G_prog, x, t, 1) + mp.diff(lambda s: flux_G(s, t), x, 1))
        max_res = max(max_res, r_mass, r_Gdef, r_mom)
    seam_val = abs(eta_fn(L / 2, mp.mpf(0)))
    print(f"  :serre_solitary seam amplitude at ±48: {mp.nstr(seam_val, 4)}")
    return max_res


# 12. :serre_cnoidal
def check_serre_cnoidal():
    d = mp.mpf(1)
    g = mp.mpf(1)
    H_w = mp.mpf(1) / 8
    h = d - H_w * (1 + mp.pi / (2 * K_HALF * K_HALF))
    P = h * (h + H_w) * (h + 2 * H_w)
    c = mp.sqrt(g * P) / d
    kappa = mp.sqrt(3 * H_w / (2 * P))
    L = 2 * K_HALF / kappa

    def eta_fn(x, t):
        y, _, _ = cn2_series(kappa * (x - c * t))
        return h + H_w * (1 + y) - d

    def G_prog(x, t):
        y, y_z, y_zz = cn2_series(kappa * (x - c * t))
        eta = h + H_w * (1 + y) - d
        eta_x = H_w * kappa * y_z
        eta_xx = H_w * kappa * kappa * y_zz
        return c * eta - c * d * (eta_x * eta_x + (d + eta) * eta_xx) / 3

    def H_fn(x, t):
        return d + eta_fn(x, t)

    def u_fn(x, t):
        return c * (1 - d / H_fn(x, t))

    def G_def(x, t):
        H = H_fn(x, t)
        u = u_fn(x, t)
        term = mp.diff(lambda s: H_fn(s, t) ** 3 * d_x(u_fn, s, t, 1), x, 1)
        return H * u - term / 3

    def flux_G(x, t):
        H = H_fn(x, t)
        u = u_fn(x, t)
        u_x = d_x(u_fn, x, t, 1)
        return u * G_prog(x, t) + g * H * H / 2 - 2 * (H ** 3) * (u_x ** 2) / 3

    max_res = mp.mpf(0)
    for x, t in rand_pts(-float(L) / 2, float(L) / 2, 0.0, 10.0):
        r_mass = abs(d_t(H_fn, x, t, 1) + mp.diff(lambda s: H_fn(s, t) * u_fn(s, t), x, 1))
        r_Gdef = abs(G_prog(x, t) - G_def(x, t))
        r_mom = abs(d_t(G_prog, x, t, 1) + mp.diff(lambda s: flux_G(s, t), x, 1))
        max_res = max(max_res, r_mass, r_Gdef, r_mom)
    print(f"  :serre_cnoidal h = {mp.nstr(h, 10)}, c = {mp.nstr(c, 10)}, kappa = {mp.nstr(kappa, 10)}, L = {mp.nstr(L, 10)}")
    return max_res


checks = [
    ("linear", check_linear),
    ("soliton", check_soliton),
    ("bound_state", check_bound_state),
    ("breather", check_breather),
    ("plane_wave", check_plane_wave),
    ("viscous_bore", lambda: check_bore(0)),
    ("carried_bore", lambda: check_bore(1)),
    ("cnoidal", lambda: check_kdv_train(1)),
    ("steady_train", lambda: check_kdv_train(0)),
    ("overtaking", check_overtaking),
    ("serre_solitary", check_serre_solitary),
    ("serre_cnoidal", check_serre_cnoidal),
]

for name, fn in checks:
    res = fn()
    print(f":{name:<16s} max residual (60 dps, 10 random pts) = {mp.nstr(res, 4)}")
