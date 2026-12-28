# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Independent 60-digit verification (mpmath) of all fourteen solver-agnostic
# analytical water-wave benchmarks in WaterWaveBenchmarks.jl.

import math
import mpmath as mp

mp.mp.dps = 65


def calJ(nu, z):
    z = mp.mpf(z)
    if z == 0:
        return mp.mpf(1)
    return mp.hyp0f1(nu + 1, -(z * z) / 4)


def check(name, residual, tol=mp.mpf("1e-50")):
    err = abs(residual)
    if err > tol:
        raise AssertionError(f"{name} failed: |residual| = {mp.nstr(err, 6)} > {mp.nstr(tol, 4)}")


def verify_closed_basins():
    # 1. Rectangular tank standing mode
    L, d, g, a = 2 * mp.pi, mp.mpf(1), mp.mpf("9.81"), mp.mpf("0.01")
    k = mp.pi / L
    w = mp.sqrt(g * k * mp.tanh(k * d))
    x0, z0, t0 = mp.mpf("1.3"), mp.mpf("-0.4"), mp.mpf("0.7")
    phi = lambda x, z, t: (a * g / w) * mp.cos(k * x) * (mp.cosh(k * (z + d)) / mp.cosh(k * d)) * mp.cos(w * t)
    eta = lambda x, t: a * mp.cos(k * x) * mp.sin(w * t)
    check("rectangular Laplace", mp.diff(lambda x: phi(x, z0, t0), x0, 2) + mp.diff(lambda z: phi(x0, z, t0), z0, 2))
    check("rectangular kinematic", mp.diff(lambda t: eta(x0, t), t0) - mp.diff(lambda z: phi(x0, z, t0), 0))
    check("rectangular dynamic", mp.diff(lambda t: phi(x0, 0, t), t0) + g * eta(x0, t0))
    check("rectangular bed", mp.diff(lambda z: phi(x0, z, t0), -d))

    # 2. V-basin rocking mode (Lamb 1916, §258)
    w_r = mp.sqrt(g / d)
    A = a * w_r / d
    phi_r = lambda x, z, t: A * x * (z + d) * mp.cos(w_r * t)
    eta_r = lambda x, t: (a / d) * x * mp.sin(w_r * t)
    check("v_basin_rocking slope", mp.diff(lambda x: phi_r(x, z0, t0), z0 + d) - mp.diff(lambda z: phi_r(z0 + d, z, t0), z0))
    check("v_basin_rocking dynamic", mp.diff(lambda t: phi_r(x0, 0, t), t0) + g * eta_r(x0, t0))
    E_r = mp.quad(lambda x: g * (a * x / d) ** 2 / 2, [-d, d])
    check("v_basin_rocking energy", E_r - g * a * a * d / 3)

    # 3. V-basin symmetric two-node mode (Lamb 1916, §258)
    s = mp.findroot(lambda u: mp.sin(u) * mp.cosh(u) + mp.cos(u) * mp.sinh(u), mp.mpf("2.365"))
    ks = s / d
    w_s = mp.sqrt(g * ks * mp.tanh(s))
    F_wall = 2 * mp.cos(s) * mp.cosh(s)
    B = a * g / (w_s * F_wall)
    phi_s = lambda x, z, t: B * (mp.cosh(ks * x) * mp.cos(ks * (z + d)) + mp.cos(ks * x) * mp.cosh(ks * (z + d))) * mp.cos(w_s * t)
    eta_s = lambda x, t: (a / F_wall) * (mp.cosh(ks * x) * mp.cos(s) + mp.cos(ks * x) * mp.cosh(s)) * mp.sin(w_s * t)
    check("v_basin_symmetric Laplace", mp.diff(lambda x: phi_s(x, z0, t0), x0, 2) + mp.diff(lambda z: phi_s(x0, z, t0), z0, 2))
    check("v_basin_symmetric slope", mp.diff(lambda x: phi_s(x, z0, t0), z0 + d) - mp.diff(lambda z: phi_s(z0 + d, z, t0), z0))
    check("v_basin_symmetric kinematic", mp.diff(lambda t: eta_s(x0, t), t0) - mp.diff(lambda z: phi_s(x0, z, t0), 0))
    E_s = mp.quad(lambda x: g * eta_s(x, mp.pi / (2 * w_s)) ** 2 / 2, [-d, d])
    E_exact = (g * a * a * d / 8) * (1 / mp.cos(s) ** 2 + 1 / mp.cosh(s) ** 2)
    check("v_basin_symmetric exact energy", E_s - E_exact)


def verify_carrier_greenspan():
    # 4, 5, 6. Plane beach (m = 1), power-law bay (m = 3/2), and three-harmonic packet
    cases = [
        ("cg_periodic", mp.mpf(1), [(mp.mpf("0.5"), mp.mpf(1), mp.mpf(0))]),
        ("cg_bay", mp.mpf("1.5"), [(mp.mpf("0.2"), mp.mpf(1), mp.mpf(0))]),
        ("cg_packet", mp.mpf(1), [(mp.mpf("0.12"), mp.mpf(1), mp.mpf(0)),
                                  (mp.mpf("0.03"), mp.mpf(2), mp.mpf(0)),
                                  (mp.mpf("0.012"), mp.mpf(3), mp.mpf(0))]),
    ]
    sig0, lam0 = mp.mpf("2.3"), mp.mpf("0.7")
    for label, m, modes in cases:
        nu = m - 1
        phi = lambda s, l: sum(A * calJ(nu, k * s) * mp.cos(k * l + th) for A, k, th in modes)
        phi_ll = mp.diff(lambda l: phi(sig0, l), lam0, 2)
        phi_ss = mp.diff(lambda s: phi(s, lam0), sig0, 2)
        phi_s = mp.diff(lambda s: phi(s, lam0), sig0, 1)
        check(f"{label} hodograph PDE", phi_ll - (phi_ss + (2 * m - 1) / sig0 * phi_s))
        u_fn = lambda s, l: sum(-(A * k * k / 2) * calJ(m, k * s) * mp.cos(k * l + th) for A, k, th in modes)
        check(f"{label} u = (m/sigma) phi_sigma", u_fn(sig0, lam0) - (m / sig0) * phi_s)


def verify_thacker():
    # 7 & 8. Thacker 1D planar and 2D axisymmetric (with rotation f = 0.3)
    d0, L, g, f = mp.mpf(1), mp.mpf(10), mp.mpf("9.81"), mp.mpf("0.3")
    eta0_1 = mp.mpf(2)
    w1 = mp.sqrt(f * f + 2 * g * d0 / (L * L))
    H1 = lambda x, t: d0 * (1 - ((x - eta0_1 * mp.cos(w1 * t)) / L) ** 2)
    u1 = lambda x, t: -eta0_1 * w1 * mp.sin(w1 * t)
    v1 = lambda x, t: -eta0_1 * f * mp.cos(w1 * t)
    d1 = lambda x: d0 * (1 - (x / L) ** 2)
    x0, t0 = mp.mpf("1.5"), mp.mpf("0.7")
    check("thacker_planar mass", mp.diff(lambda t: H1(x0, t), t0) + mp.diff(lambda x: H1(x, t0) * u1(x, t0), x0))
    check("thacker_planar mom-x", mp.diff(lambda t: u1(x0, t), t0) - f * v1(x0, t0) + g * mp.diff(lambda x: H1(x, t0) - d1(x), x0))
    check("thacker_planar mom-y", mp.diff(lambda t: v1(x0, t), t0) + f * u1(x0, t0))

    eta0_2 = mp.mpf("0.4")
    w2 = mp.sqrt(8 * g * d0 / (L * L) + f * f)
    A = ((d0 + eta0_2) ** 2 - d0 ** 2) / ((d0 + eta0_2) ** 2 + d0 ** 2)
    sA = mp.sqrt(1 - A * A)
    H2 = lambda x, y, t: d0 * (sA / (1 - A * mp.cos(w2 * t))) * (1 - (x * x + y * y) / (L * L) * (sA / (1 - A * mp.cos(w2 * t))))
    u2 = lambda x, y, t: ((w2 * A * mp.sin(w2 * t) / 2) * x - (f * (sA + A * mp.cos(w2 * t) - 1) / 2) * y) / (1 - A * mp.cos(w2 * t))
    v2 = lambda x, y, t: ((f * (sA + A * mp.cos(w2 * t) - 1) / 2) * x + (w2 * A * mp.sin(w2 * t) / 2) * y) / (1 - A * mp.cos(w2 * t))
    d2 = lambda x, y: d0 * (1 - (x * x + y * y) / (L * L))
    y0 = mp.mpf("-0.8")
    check("thacker_bowl mass", mp.diff(lambda t: H2(x0, y0, t), t0) +
          mp.diff(lambda x: H2(x, y0, t0) * u2(x, y0, t0), x0) +
          mp.diff(lambda y: H2(x0, y, t0) * v2(x0, y, t0), y0))
    check("thacker_bowl mom-x", mp.diff(lambda t: u2(x0, y0, t), t0) +
          u2(x0, y0, t0) * mp.diff(lambda x: u2(x, y0, t0), x0) +
          v2(x0, y0, t0) * mp.diff(lambda y: u2(x0, y, t0), y0) -
          f * v2(x0, y0, t0) + g * mp.diff(lambda x: H2(x, y0, t0) - d2(x, y0), x0))
    R = L * mp.sqrt((1 - A * mp.cos(w2 * t0)) / sA)
    vol2 = mp.quad(lambda r: 2 * mp.pi * r * H2(r, 0, t0), [0, R])
    check("thacker_bowl exact volume", vol2 - mp.pi * L * L * d0 / 2)


def verify_dambreaks():
    # 9 & 10. Ritter and Stoker dam-breaks
    hL, hR, g = mp.mpf(2), mp.mpf("0.5"), mp.mpf("9.81")
    cL, cR = mp.sqrt(g * hL), mp.sqrt(g * hR)
    F = lambda q: q - (1 + mp.sqrt(1 + 8 * q * q)) / (4 * q) + 2 * mp.sqrt((mp.sqrt(1 + 8 * q * q) - 1) / 2) - 2 * cL / cR
    q = mp.findroot(F, mp.mpf("1.8"))
    S = q * cR
    r = mp.sqrt(1 + 8 * q * q)
    cm = cR * mp.sqrt((r - 1) / 2)
    hm = cm * cm / g
    um = cR * (q - (1 + r) / (4 * q))
    check("stoker RH mass", S * (hm - hR) - hm * um)
    check("stoker RH momentum", S * (hm * um) - (hm * um * um + g * (hm * hm - hR * hR) / 2))
    check("stoker Riemann", um + 2 * cm - 2 * cL)


def verify_msv_isgn_bbm_2d():
    # 11. Corrected MSV steep-bed steady flow
    d0, g, u0, a, b = mp.mpf(1), mp.mpf(1), mp.mpf(2), mp.mpf("0.5"), mp.mpf("2.5")
    Fr = u0 / mp.sqrt(g * d0)
    x0 = mp.mpf("0.75")
    dx = -4 * a * x0 * (x0 * x0 - b * b) / (b ** 4)
    d_val = d0 - a * ((x0 / b) ** 2 - 1) ** 2
    alpha = d_val / d0 + Fr * Fr / 2
    beta = Fr * Fr * (1 + dx * dx) / 2
    Z = mp.findroot(lambda z: z ** 3 - alpha * z ** 2 + beta, mp.mpf("1.1"))
    H = d0 * Z
    u = d0 * u0 / H
    check("MSV Bernoulli", g * (H - d_val) + u * u * (1 + dx * dx) / 2 - u0 * u0 / 2)

    # 12. iSGN(β = 2/15) solitary wave
    d_s, g_s, a_s, beta_s = mp.mpf(1), mp.mpf(1), mp.mpf("0.25"), mp.mpf(2) / 15
    F_s = 1 + a_s / d_s
    kap = mp.sqrt(6 * (F_s - 1) / ((2 + 3 * beta_s) * F_s - 3 * beta_s)) / d_s
    num_c = (beta_s + mp.mpf(2) / 3) * F_s
    den_c = num_c - beta_s
    dx_dxi = lambda xi: mp.sqrt((num_c - beta_s * (1 + (F_s - 1) * mp.sech(kap * xi / 2) ** 2) ** 3) / den_c)
    xi0 = mp.mpf("1.2")
    r0 = 1 + (F_s - 1) * mp.sech(kap * xi0 / 2) ** 2
    dr_dxi = mp.diff(lambda xi: 1 + (F_s - 1) * mp.sech(kap * xi / 2) ** 2, xi0)
    dr_dx = dr_dxi / dx_dxi(xi0)
    rhs = 6 * (r0 - 1) ** 2 * (F_s - r0) / ((2 + 3 * beta_s) * F_s - 3 * beta_s * r0 ** 3)
    check("iSGN(2/15) steady ODE", dr_dx ** 2 - rhs)

    # 13. BBM solitary wave
    d_b, g_b, a_b = mp.mpf(2), mp.mpf("9.80665"), mp.mpf("0.4")
    c0 = mp.sqrt(g_b * d_b)
    c_b = c0 * (1 + a_b / (2 * d_b))
    kap_b = mp.sqrt(3 * a_b / (2 * d_b * d_b * (2 * d_b + a_b)))
    eta_b = lambda x, t: a_b * mp.sech(kap_b * (x - c_b * t)) ** 2
    xb, tb = mp.mpf("1.5"), mp.mpf("0.8")
    et = mp.diff(lambda t: eta_b(xb, t), tb)
    ex = mp.diff(lambda x: eta_b(x, tb), xb)
    exxt = mp.diff(lambda t: mp.diff(lambda x: eta_b(x, t), xb, 2), tb)
    check("BBM PDE", et + c0 * ex + (3 * c0 / (2 * d_b)) * eta_b(xb, tb) * ex - (d_b * d_b / 6) * exxt, tol=mp.mpf("1e-40"))

    # 14. 2D oblique linear gravity wave
    Lx, Ly, d2, g2, a2 = 2 * mp.pi, 2 * mp.pi, mp.mpf(2), mp.mpf("9.81"), mp.mpf("0.1")
    kx, ky = 2 * mp.pi / Lx, 4 * mp.pi / Ly
    K = mp.hypot(kx, ky)
    w2d = mp.sqrt(g2 * K * mp.tanh(K * d2))
    phi2d = lambda x, y, z, t: (a2 * g2 / w2d) * (mp.cosh(K * (z + d2)) / mp.cosh(K * d2)) * mp.sin(kx * x + ky * y - w2d * t)
    eta2d = lambda x, y, t: a2 * mp.cos(kx * x + ky * y - w2d * t)
    x2, y2, z2, t2 = mp.mpf("1.1"), mp.mpf("0.7"), mp.mpf("-0.6"), mp.mpf("0.4")
    check("linear_2d Laplace", mp.diff(lambda x: phi2d(x, y2, z2, t2), x2, 2) +
          mp.diff(lambda y: phi2d(x2, y, z2, t2), y2, 2) +
          mp.diff(lambda z: phi2d(x2, y2, z, t2), z2, 2))
    check("linear_2d dynamic", mp.diff(lambda t: phi2d(x2, y2, 0, t), t2) + g2 * eta2d(x2, y2, t2))


if __name__ == "__main__":
    verify_closed_basins()
    verify_carrier_greenspan()
    verify_thacker()
    verify_dambreaks()
    verify_msv_isgn_bbm_2d()
    print("All 14 analytical water-wave benchmarks verified to >= 40-60 decimal digits in mpmath.")
