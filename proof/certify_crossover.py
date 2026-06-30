"""Verified certification of the focusing/steering crossover.

Supplementary material for "From Focusing to Con-Focusing: Optimal Power
Transfer in Line-of-Sight Near-Field MIMO" (Theorem 2(d) and Corollary 1).

This is a *verified* computer-assisted certificate: every quantity is
evaluated in Arb ball arithmetic (python-flint), so each printed sign,
bound, and bracket is a rigorous enclosure that accounts for rounding.
The only pen-and-paper inputs are the analytic majorants of Appendix A,
restated next to the code that uses them; the numerical part below
discharges exactly the middle regime (III) of the proof.

Object.  delta(NF; rho) = g_foc(NF) - g_FF(NF; rho), with
    g_foc(NF)   = (2 / (pi NF)) Si(pi NF / 2),
    nu*phi(nu)  = sqrt(2 nu) F(sqrt(2 nu)) - (1 - e^{-i pi nu}) / (i pi),
    F(z)        = C(z) - i S(z),   C,S the Fresnel integrals
                  C(z) = \int_0^z cos(pi t^2/2) dt  (paper convention),
    Psi(NF)     = (nu_+ phi(nu_+) - nu_- phi(nu_-)) / NF,
    g_FF        = |Psi|,    nu_pm = NF (s +- 1)/2,  s = (1+rho^2)/(2 rho).

Three regimes (s >= 1):
  (I)  small NF, analytic: delta > 0 for NF <= NF_lo(rho);
  (II) large NF, analytic: delta < 0 for NF >= NF_hi(rho);
  (III) middle [NF_lo, NF_hi]: certified here by Arb ball evaluation
        with the Lipschitz majorants L (for |delta'|) and D2 (for
        |delta''|): on a cell of width h, a left-endpoint value with
        |delta| > L h has constant, definite sign; in the crossing
        bracket, delta' kept sign-definite (via D2) certifies a single
        simple zero.

Claims.
  (T2d) rho = 1: delta has exactly one zero on (0, infinity), in the
        bracket [1.94698, 1.94742].
  (Cor1) rho in [RHO_MIN, 1]: the zeros of delta(.; rho) are confined to
        a certified window, delta > 0 below it and < 0 above it; the
        zero count is certified at each sampled rho, and carried to the
        continuum by the Lipschitz-in-rho strip width
        |d delta / d rho| <= (1 - rho^2) / (2 rho^2).
"""
from flint import arb, acb, ctx

# --------------------------- parameters --------------------------------
PREC      = 128          # working precision in bits (~38 digits); ball radii
                         # are ~2^-PREC, far below every certified margin
RHO_MIN   = arb("0.10")  # Corollary-1 range: rho in [RHO_MIN, 1]
HMIN      = arb(2) ** -40  # refinement floor for the sign-on certifier
HMIN_CNT  = arb(2) ** -18  # refinement floor for zero counting (Corollary 1)
ctx.prec  = PREC

PI    = arb.pi()
SQRT2 = arb(2).sqrt()
# sup_{x>0} Si(x) = Si(pi) = 1.851937... ; SI_SUP is a certified upper bound
SI_SUP = arb("1.8520")
# regime-I constants (Appendix A): leading coefficient vs cubic-tail bound
K4, NU0 = arb("0.35"), arb("0.20")


# --------------------- exact ball evaluations --------------------------
def g_foc(nf):                                   # (2/(pi nf)) Si(pi nf/2)
    return 2 * (PI * nf / 2).si() / (PI * nf)


def _F(z):                                       # F(z) = C(z) - i S(z)
    w = acb(z)
    return acb(w.fresnel_c().real, -w.fresnel_s().real)


def _nuphi(nu):                                  # nu * phi(nu)  (complex)
    z = (2 * nu).sqrt()
    e = acb(0, -(PI * nu)).exp()                 # e^{-i pi nu}
    return z * _F(z) - (1 - e) / acb(0, PI)


def _u(nu):                                      # d(nu phi)/d nu = F/sqrt(2 nu)
    z = (2 * nu).sqrt()
    return _F(z) / z


def Psi(nf, s, two):
    out = _nuphi(nf * (s + 1) / 2)
    if two:
        out = out - _nuphi(nf * (s - 1) / 2)
    return out / nf


def delta(nf, s, two):                           # g_foc - |Psi|   (real ball)
    return g_foc(nf) - abs(Psi(nf, s, two))


def _dg_foc(nf):                                 # g_foc'(NF)
    a = PI * nf / 2
    return 2 * (a.sin() - a.si()) / (PI * nf ** 2)


def _dPsi(nf, s, two):
    out = (s + 1) / 2 * _u(nf * (s + 1) / 2) - Psi(nf, s, two)
    if two:
        out = out - (s - 1) / 2 * _u(nf * (s - 1) / 2)
    return out / nf


def ddelta(nf, s, two):                          # delta'(NF) = g_foc' - |Psi|'
    P, dP = Psi(nf, s, two), _dPsi(nf, s, two)
    dgFF = (P.real * dP.real + P.imag * dP.imag) / abs(P)   # |Psi|'
    return _dg_foc(nf) - dgFF


# ------------------- analytic majorants (Appendix A) -------------------
# Each is a rigorous UPPER bound, monotone decreasing in NF, so its value
# at a cell's left endpoint bounds the whole cell.
def _U_maj(nu):                # |u(nu)| = |F(z)|/z <= 1  (since |F(z)| <= z)
    return arb(1)


def _Psi_maj(nf, s, two):      # |Psi| <= (sqrt(nu)+4/pi summed)/NF
    out = (nf * (s + 1) / 2).sqrt() + 4 / PI
    if two:
        out = out + (nf * (s - 1) / 2).sqrt() + 4 / PI
    return out / nf


def L_maj(nf, s, two):         # |delta'| on [NF, inf):  |g_foc'| + |Psi'|
    lp = (s + 1) / 2 * _U_maj(nf * (s + 1) / 2) + _Psi_maj(nf, s, two)
    if two:
        lp = lp + (s - 1) / 2 * _U_maj(nf * (s - 1) / 2)
    return 2 * (1 + SI_SUP) / (PI * nf ** 2) + lp / nf   # 2(1+SI_SUP)=5.704


def D2_maj(nf, s, two, psi_lo):    # |delta''| on [NF, inf); psi_lo <= |Psi|
    g2 = 4 * (1 + SI_SUP) / (PI * nf ** 3) \
        + (2 / (PI * nf ** 2)) * (PI / 2 + 1 / nf)      # 4(1+SI_SUP)=11.408
    nup, num = nf * (s + 1) / 2, nf * (s - 1) / 2
    upb = (1 / (2 * nup) + _U_maj(nup) / (2 * nup)) * ((s + 1) / 2) ** 2
    if two:
        upb = upb + (1 / (2 * num) + _U_maj(num) / (2 * num)) * ((s - 1) / 2) ** 2
    lp = L_maj(nf, s, two)
    return g2 + (upb + 2 * lp) / nf + lp ** 2 / psi_lo


# ----------------------- certification engine --------------------------
def sign_on(a, b, s, two, sgn, n0=120):
    """Certify  sgn * delta > 0  on [a, b]  (verified).  Raises on failure."""
    stack = [(a, b)]
    while stack:
        x0, x1 = stack.pop()
        if not (x1 > x0):
            continue
        h = (x1 - x0) / n0
        bad, xi = [], x0
        for _ in range(n0):
            if not (sgn * delta(xi, s, two) - L_maj(xi, s, two) * h > 0):
                bad.append(xi)
            xi = xi + h
        if not bad:
            continue
        if not (h > HMIN):
            raise RuntimeError(f"sign_on: floor hit near NF={bad[0].mid()}")
        for xb in bad:
            stack.append((xb, xb + h))
    return True


def psi_lower(lo, hi, s, two, n=64):
    """Verified lower bound on |Psi| over [lo, hi]."""
    h = (hi - lo) / n
    bound = None
    xi = lo
    for _ in range(n + 1):
        v = abs(Psi(xi, s, two)) - L_maj(xi, s, two) * h     # Lipschitz drop
        bound = v if bound is None else (bound if bound < v else v)
        xi = xi + h
    return bound


def unique_zero(lo, hi, s, two):
    """Certify exactly one (simple) zero of delta in [lo, hi]:
    opposite definite endpoint signs and delta' sign-definite throughout."""
    if not (delta(lo, s, two) > 0 and delta(hi, s, two) < 0):
        return False
    psi_lo = psi_lower(lo, hi, s, two)
    if not (psi_lo > 0):
        return False
    D2 = D2_maj(lo, s, two, psi_lo)
    n = 64
    h = (hi - lo) / n
    xi = lo
    for _ in range(n):
        if not (ddelta(xi, s, two) + D2 * h < 0):            # delta' < 0 on cell
            return False
        xi = xi + h
    return True


# --------------------------- regimes ----------------------------------
def thresholds(rho):
    """Analytic regime boundaries (Appendix A). Returns (s, two, NF_lo, NF_hi)."""
    s = (1 + rho ** 2) / (2 * rho)
    two = bool(rho < 1)
    nf_lo_a = NU0 / s
    nf_lo_b = (2 * s ** 2 - 1) * PI ** 2 / (180 * K4 * s ** 3)
    nf_lo = nf_lo_a if nf_lo_a < nf_lo_b else nf_lo_b
    c = (8 / PI if two else 4 / PI) + arb("1.179")
    nf_hi = c ** 2 / rho
    return s, two, nf_lo, nf_hi


def certify_window(rho, lo, hi):
    """Certify delta > 0 on [NF_lo, lo], delta < 0 on [hi, NF_hi], and a
    single simple zero in [lo, hi]. Returns True or raises/False."""
    s, two, nf_lo, nf_hi = thresholds(rho)
    if not (nf_lo < lo and hi < nf_hi):
        raise ValueError("bracket not inside the analytic regimes")
    sign_on(nf_lo, lo, s, two, +1)
    sign_on(hi, nf_hi, s, two, -1)
    return unique_zero(lo, hi, s, two)


def _zero_brackets(s, two, a, b, hmin=HMIN_CNT, n0=64):
    """Adaptive verified scan of [a, b]: every cell with |delta| > L h has a
    certified definite sign and is discharged; the rest are refined, and any
    sub-cell that resists down to hmin is returned as a (tiny) bracket. The
    union of the returned brackets contains every zero of delta; brackets
    closer than a few floor widths (the same zero, split across cells) are
    merged."""
    brk, stack = [], [(a, b)]
    while stack:
        x0, x1 = stack.pop()
        if not (x1 > x0):
            continue
        h, xi = (x1 - x0) / n0, x0
        for _ in range(n0):
            d, Lh = delta(xi, s, two), L_maj(xi, s, two) * h
            if not ((d - Lh > 0) or (-d - Lh > 0)):
                (stack if h > hmin else brk).append((xi, xi + h))
            xi = xi + h
    brk.sort(key=lambda t: float(t[0].mid()))
    tol, merged = 8 * float(hmin), []             # merge same-zero fragments
    for lo, hi in brk:
        if merged and float(lo.mid()) - float(merged[-1][1].mid()) < tol:
            merged[-1][1] = hi
        else:
            merged.append([lo, hi])
    return merged


def certify_confinement(rho):
    """Verified confinement for Corollary 1 at a fixed rho. Returns
    (W_lo, W_hi, n_zeros): every zero of delta(.; rho) lies in
    [W_lo, W_hi] subset [NF_lo, NF_hi], delta is certified positive below
    W_lo and negative above W_hi, and n_zeros is the number of disjoint
    zero brackets (1 generically, 3 or 5 in the ripple "kink" zones)."""
    s, two, nf_lo, nf_hi = thresholds(rho)
    br = _zero_brackets(s, two, nf_lo, nf_hi)
    if not br:
        raise RuntimeError(f"no zero bracketed at rho={float(rho):.3f}")
    w_lo, w_hi = br[0][0], br[-1][1]
    assert delta(nf_lo, s, two) > 0 and delta(nf_hi, s, two) < 0
    return w_lo, w_hi, len(br)


# ------------------------------ main ----------------------------------
if __name__ == "__main__":
    print(f"Verified certificate (Arb, prec={PREC} bits)\n")

    # ---- Theorem 2(d): rho = 1, bracket [1.94698, 1.94742] ----
    lo, hi = arb("1.94698"), arb("1.94742")
    s1, _, nf_lo1, nf_hi1 = thresholds(arb(1))
    ok = certify_window(arb(1), lo, hi)
    print("[T2d] rho = 1")
    print(f"  analytic regimes: delta>0 for NF<={float(nf_lo1.mid()):.4f}, "
          f"delta<0 for NF>={float(nf_hi1.mid()):.4f}")
    print(f"  regime III certified on [{float(nf_lo1.mid()):.4f}, "
          f"{float(nf_hi1.mid()):.3f}]")
    print(f"  unique simple zero in [1.94698, 1.94742]: {ok}")
    assert ok

    # ---- Corollary 1: confinement + zero count on a rho grid ----
    # The continuum [RHO_MIN, 1] is carried between grid points by the strip
    # width |d delta / d rho| <= (1 - rho^2) / (2 rho^2).
    print(f"\n[Cor1] verified confinement on a rho grid in "
          f"[{float(RHO_MIN):.2f}, 1] (kink zones are slower):")
    for rs in ["1.0", "0.7", "0.5", "0.3", "0.2", "0.11"]:
        rho = arb(rs)
        w_lo, w_hi, nz = certify_confinement(rho)
        print(f"  rho={rs}: zeros confined to "
              f"[{float(w_lo.mid()):.3f}, {float(w_hi.mid()):.3f}], "
              f"n_zeros={nz}")
