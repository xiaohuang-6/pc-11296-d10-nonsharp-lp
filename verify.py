#!/usr/bin/env python3
"""Standalone exact-rational and Arb-ball verifier for the dimension-10
Cohn-Elkies dual linear programming bound in M_5(Gamma_0(48), chi_{-3}).

Verifies:
  1. Explicit bases of M_5(Gamma_0(M), chi_{-3}) for M in {6, 12, 24, 48}
     using Eisenstein series and holomorphic eta-quotients (Ligozat criteria),
     matching the exact Cohen-Oesterle dimensions (and dim S_5(3, chi_{-3})=0).
  2. Exact Fricke involution w_48 on all 38 basis elements (plus 256-bit Arb
     numerical consistency check at z = i/sqrt(48)).
  3. Exact primal-dual feasibility constraints a_0=1, a_1..a_6=0, b_0>0, and
     certified Arb enclosure of the lower bound on Delta_LP(10) strictly above
     the Cohn-de Laat-Salmon three-point bound 0.143411.
  4. Exact Hecke split M_5 = E_5 + S_5 via T_5^2 - 624^2 I.
  5. Exact rational uniform Eisenstein lower bounds c_E^(a), c_E^(b) > 0 for
     all n >= 1 (finite case split plus geometric tails and S(u) >= 191/192).
  6. Exact algebraic newform-lift decomposition of S_5(Gamma_0(48), chi_{-3})
     over Q, Q[t]/(t^2+2), and Q[a]/(a^4+2272a^2+541696), exact sublevel
     membership (levels 6, 12, 24), exact twist identities, zero-residual
     reconstruction on 1 <= n <= 60 (Sturm bound 40), and 256-bit Arb
     certified upper bounds C_w^(a), C_w^(b) and crossovers n_0^(a), n_0^(b).
  7. Exact integer nonnegativity a_n >= 0 (7 <= n <= 5400), b_n >= 0
     (0 <= n <= 5400), and exact Eisenstein-over-Deligne dominance for all
     5401 <= n <= max(n_0^(a), n_0^(b)).

Run: python3 -B verify.py
"""
import json
import math
import pathlib
import sys
import time
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction
from flint import fmpz, fmpq, fmpq_mat, fmpz_poly, arb, acb, ctx

ctx.prec = 256
N = 48
K = 5
T = 7
M_SCAN = 5400


# ---------- basic arithmetic & Dirichlet characters ----------

def divisors(n):
    out = []
    d = 1
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            if d * d != n:
                out.append(n // d)
        d += 1
    return sorted(out)


def phi(n):
    return sum(1 for a in range(1, n + 1) if math.gcd(a, n) == 1)


def chi_m3(n):
    r = n % 3
    return 1 if r == 1 else (-1 if r == 2 else 0)


def chi_m4(n):
    r = n % 4
    return 1 if r == 1 else (-1 if r == 3 else 0)


def chi_12(n):
    return chi_m3(n) * chi_m4(n)


def to_fmpq(x):
    if isinstance(x, fmpq):
        return x
    if isinstance(x, Fraction):
        return fmpq(x.numerator, x.denominator)
    return fmpq(int(x))


def to_frac(x):
    if isinstance(x, Fraction):
        return x
    if isinstance(x, fmpq):
        return Fraction(int(x.p), int(x.q))
    return Fraction(int(x))


def _arb_point_to_frac(pt):
    """Exact dyadic rational for an arb ball with zero radius (e.g. x.upper())."""
    assert pt.rad() == 0, "Expected exact point ball"
    m, e = pt.man_exp()
    mi, ei = int(m), int(e)
    return Fraction(mi << ei, 1) if ei >= 0 else Fraction(mi, 1 << (-ei))


def arb_upper_frac(x):
    """Return an exact dyadic rational >= sup(x) (strict outward-rounded ceiling)."""
    assert isinstance(x, arb)
    return _arb_point_to_frac(x.upper())


def arb_lower_frac(x):
    """Return an exact dyadic rational <= inf(x) (strict outward-rounded floor)."""
    assert isinstance(x, arb)
    return _arb_point_to_frac(x.lower())


def frac_floor_str(fr, digits):
    """Format exact Fraction rounded strictly downward (ROUND_FLOOR) to `digits` decimals."""
    assert isinstance(fr, Fraction)
    q = Decimal(10) ** (-digits)
    prec = max(120, len(str(abs(fr.numerator))) + len(str(fr.denominator)) + digits + 20)
    with localcontext() as c:
        c.prec = prec
        d = (Decimal(fr.numerator) / Decimal(fr.denominator)).quantize(q, rounding=ROUND_FLOOR)
    assert Fraction(d) <= fr
    return f"{d:.{digits}f}"


def frac_ceil_str(fr, digits):
    """Format exact Fraction rounded strictly upward (ROUND_CEILING) to `digits` decimals."""
    assert isinstance(fr, Fraction)
    q = Decimal(10) ** (-digits)
    prec = max(120, len(str(abs(fr.numerator))) + len(str(fr.denominator)) + digits + 20)
    with localcontext() as c:
        c.prec = prec
        d = (Decimal(fr.numerator) / Decimal(fr.denominator)).quantize(q, rounding=ROUND_CEILING)
    assert Fraction(d) >= fr
    return f"{d:.{digits}f}"


def check_dim_formula(lvl, k, cond_D=3):
    """Cohen-Oesterle dimension formula for M_k(Gamma_0(lvl), chi_{-3}), k>=3 odd."""
    assert k >= 3 and k % 2 == 1 and lvl % cond_D == 0
    primes = [p for p in range(2, lvl + 1) if lvl % p == 0 and all(p % q != 0 for q in range(2, p))]
    idx = lvl
    for p in primes:
        idx = idx * (p + 1) // p
    gk = Fraction(0) if k % 2 == 1 and lvl % 3 == 0 else (Fraction(-1, 4) if k % 4 == 1 else Fraction(1, 4))
    # Standard Cohen-Oesterle elliptic-order-3 coefficient: mu_k = floor(k/3) - (k-1)/3
    # (equals +1/3, 0, -1/3 for k === 0, 1, 2 mod 3)
    mk = Fraction(k // 3) - Fraction(k - 1, 3)
    nu2 = sum(chi_m3(x) for x in range(lvl) if (x * x + 1) % lvl == 0)
    assert nu2 == 0
    nu3 = sum(chi_m3(x) for x in range(lvl) if (x * x + x + 1) % lvl == 0)
    dimE = sum(phi(math.gcd(d, lvl // d)) for d in divisors(lvl) if (lvl // math.gcd(d, lvl // d)) % cond_D == 0)
    dimM = Fraction(k - 1, 12) * idx + gk * nu2 + mk * nu3 + Fraction(dimE, 2)
    assert dimM.denominator == 1
    return int(dimM), dimE, int(dimM) - dimE, idx


# ---------- eta-quotients (Ligozat checks + certified q-expansion) ----------

def check_eta_spec(rd, lvl, k=K):
    """Verify Gordon-Hughes-Newman / Ligozat conditions for M_k(Gamma_0(lvl), chi_{-3})."""
    divs = divisors(lvl)
    for d, r in rd.items():
        assert d in divs and isinstance(r, int), f"Invalid divisor {d} for level {lvl}"
    assert sum(rd.values()) == 2 * k, f"Weight mismatch: {rd}"
    assert sum(d * r for d, r in rd.items()) % 24 == 0, f"cusp inf condition failed: {rd}"
    assert sum((lvl // d) * r for d, r in rd.items()) % 24 == 0, f"cusp 0 condition failed: {rd}"
    # Character condition: (-1)^k * prod d^{r_d} == -3 * (rational)^2
    # Since k=5 odd, need prod d^{r_d} == 3 * (rational)^2 (only primes 2, 3 divide 48).
    v2 = v3 = 0
    for d, r in rd.items():
        x = d
        while x % 2 == 0:
            x //= 2; v2 += r
        while x % 3 == 0:
            x //= 3; v3 += r
        assert x == 1, f"Unexpected prime factor in {d}"
    assert v2 % 2 == 0 and v3 % 2 == 1, f"Character mismatch: {rd} (v2={v2}, v3={v3})"
    # Holomorphy at every cusp (Ligozat): sum_{d|lvl} gcd(c,d)^2 * (lvl/d) * r_d >= 0 for all c | lvl
    for c in divs:
        ord_val = sum((math.gcd(c, d) ** 2) * (lvl // d) * r for d, r in rd.items())
        assert ord_val >= 0, f"Pole at cusp c={c} for {rd}: {ord_val}"
    # Return exact shift = ord_inf and (v2, v3) for Fricke factor
    shift = sum(d * r for d, r in rd.items()) // 24
    assert shift >= 0
    return shift, v2, v3


def eta_dual_factor(rd, lvl=N, k=K):
    assert lvl == 48 and k == 5
    _, v2, v3 = check_eta_spec(rd, lvl, k)
    # 48^{5/2} * 2^{-v2/2} * 3^{-v3/2} = 2^{10 - v2/2} * 3^{(5 - v3)/2}
    p2 = 10 - v2 // 2
    p3 = (5 - v3) // 2
    return Fraction(2 ** max(p2, 0) * 3 ** max(p3, 0), 2 ** max(-p2, 0) * 3 ** max(-p3, 0))


def euler_pent_poly(d, deg):
    coeffs = [0] * (deg + 1)
    coeffs[0] = 1
    j = 1
    while True:
        e1 = d * (j * (3 * j - 1) // 2)
        e2 = d * (j * (3 * j + 1) // 2)
        if e1 > deg:
            break
        s = -1 if (j & 1) else 1
        coeffs[e1] = s
        if e2 <= deg:
            coeffs[e2] = s
        j += 1
    return fmpz_poly(coeffs)


def poly_inv_low_certified(p, length):
    assert p[0] == 1
    inv = fmpz_poly([1])
    two = fmpz_poly([2])
    m = 1
    while m < length:
        m2 = min(2 * m, length)
        inv = inv.mul_low(two - p.truncate(m2).mul_low(inv, m2), m2)
        m = m2
    # Self-certify exact inverse mod q^length!
    prod = p.truncate(length).mul_low(inv, length)
    assert prod == fmpz_poly([1]), "Newton power-series inversion check failed!"
    return inv


def eta_qexp_fast(rd, M):
    shift = sum(d * r for d, r in rd.items()) // 24
    deg = M - shift
    if deg < 0:
        return [0] * (M + 1)
    length = deg + 1
    num = fmpz_poly([1])
    den = fmpz_poly([1])
    for d, r in sorted(rd.items()):
        if r == 0:
            continue
        ep = euler_pent_poly(d, deg)
        if r > 0:
            num = num.mul_low(ep.pow_trunc(r, length), length)
        else:
            den = den.mul_low(ep.pow_trunc(-r, length), length)
    res = num.mul_low(poly_inv_low_certified(den, length), length) if den.degree() > 0 else num
    return [0] * shift + [int(res[i]) for i in range(length)]


def eta_qexp_schoolbook(rd, M):
    shift = sum(d * r for d, r in rd.items()) // 24
    deg = M - shift
    if deg < 0:
        return [0] * (M + 1)
    poly = [0] * (deg + 1)
    poly[0] = 1
    for d, r in sorted(rd.items()):
        if r > 0:
            for _ in range(r):
                for m in range(d, deg + 1, d):
                    for i in range(deg, m - 1, -1):
                        poly[i] -= poly[i - m]
        elif r < 0:
            for _ in range(-r):
                for m in range(d, deg + 1, d):
                    for i in range(m, deg + 1):
                        poly[i] += poly[i - m]
    return [0] * shift + poly


# ---------- Eisenstein series & exact sieve ----------

def eis_sieve(M):
    s_1_m3 = [0] * (M + 1)
    s_m3_1 = [0] * (M + 1)
    s_m4_12 = [0] * (M + 1)
    s_12_m4 = [0] * (M + 1)
    sig0 = [0] * (M + 1)
    for d in range(1, M + 1):
        d4 = d ** 4
        c3 = chi_m3(d)
        c4 = chi_m4(d)
        c12 = c3 * c4
        for q in range(1, M // d + 1):
            n = d * q
            sig0[n] += 1
            s_1_m3[n] += c3 * d4
            s_m3_1[n] += chi_m3(q) * d4
            s_m4_12[n] += chi_m4(q) * c12 * d4
            s_12_m4[n] += chi_12(q) * c4 * d4
    return sig0, s_1_m3, s_m3_1, s_m4_12, s_12_m4


def stretch_list(arr, m, M):
    out = [0] * (M + 1)
    for j in range(M // m + 1):
        out[j * m] = arr[j]
    return out


# ---------- linear algebra helpers over Q, K_B, K_C ----------

def exact_rank_and_pivots(cols, max_rows):
    """cols: list of r vectors of Fraction/fmpq; return (rank, pivot_row_indices)."""
    r = len(cols)
    M = fmpq_mat([[to_fmpq(cols[j][i]) for j in range(r)] for i in range(max_rows)])
    R, rk = M.rref()
    # Pivot columns of M^T give pivot rows of M
    Mt = M.transpose()
    Rt, rkt = Mt.rref()
    assert rkt == rk
    piv_rows = [next(i for i in range(max_rows) if Rt[row, i] != 0) for row in range(rkt)]
    return rk, piv_rows


def nullspace_fmpq(M):
    r, c = M.nrows(), M.ncols()
    R, rk = M.rref()
    pivs = [next(j for j in range(c) if R[i, j] != 0) for i in range(rk)]
    free = [j for j in range(c) if j not in pivs]
    out = []
    for fj in free:
        v = [fmpq(0)] * c
        v[fj] = fmpq(1)
        for i, pj in enumerate(pivs):
            v[pj] = -R[i, fj]
        out.append(v)
    return out


def poly_eval_mat(poly, A):
    n = A.nrows()
    res = fmpq_mat(n, n)
    Ap = fmpq_mat(n, n, [fmpq(1 if i == j else 0) for i in range(n) for j in range(n)])
    for d in range(poly.degree() + 1):
        c = fmpq(poly[d])
        if c != 0:
            res += c * Ap
        if d < poly.degree():
            Ap = Ap * A
    return res


def restrict_sub(A, vecs):
    m = len(vecs)
    n = len(vecs[0])
    Mb = fmpq_mat([[vecs[j][i] for j in range(m)] for i in range(n)])
    Rt, rk = Mb.transpose().rref()
    assert rk == m
    piv_r = [next(i for i in range(n) if Rt[row, i] != 0) for row in range(m)]
    Bp = fmpq_mat([[Mb[i, j] for j in range(m)] for i in piv_r])
    AB = A * Mb
    ABp = fmpq_mat([[AB[i, j] for j in range(m)] for i in piv_r])
    return Bp.solve(ABp)


# Exact polynomial quotient ring Q[X]/(mod_poly) using tuples of Fraction
class NumFieldElem:
    __slots__ = ("c", "mod")

    def __init__(self, c, mod):
        # mod is monic ascending tuple of Fraction of len d+1
        d = len(mod) - 1
        arr = [Fraction(x) for x in c] + [Fraction(0)] * max(0, d - len(c))
        self.mod = mod
        self.c = tuple(self._reduce(arr))

    @staticmethod
    def _red(arr, mod):
        d = len(mod) - 1
        arr = list(arr)
        while len(arr) > d:
            lead = arr.pop()
            if lead != 0:
                off = len(arr) - d
                for i in range(d):
                    arr[off + i] -= lead * mod[i]
        while len(arr) < d:
            arr.append(Fraction(0))
        return arr

    def _reduce(self, arr):
        return self._red(arr, self.mod)

    def __add__(self, other):
        if not isinstance(other, NumFieldElem):
            other = NumFieldElem([other], self.mod)
        return NumFieldElem([a + b for a, b in zip(self.c, other.c)], self.mod)

    def __sub__(self, other):
        if not isinstance(other, NumFieldElem):
            other = NumFieldElem([other], self.mod)
        return NumFieldElem([a - b for a, b in zip(self.c, other.c)], self.mod)

    def __mul__(self, other):
        if not isinstance(other, NumFieldElem):
            other = NumFieldElem([other], self.mod)
        d = len(self.mod) - 1
        prod = [Fraction(0)] * (2 * d - 1)
        for i, a in enumerate(self.c):
            if a == 0:
                continue
            for j, b in enumerate(other.c):
                prod[i + j] += a * b
        return NumFieldElem(prod, self.mod)

    def __rmul__(self, other):
        return self.__mul__(other)

    def __neg__(self):
        return NumFieldElem([-a for a in self.c], self.mod)

    def __eq__(self, other):
        if not isinstance(other, NumFieldElem):
            other = NumFieldElem([other], self.mod)
        return self.c == other.c

    def inv(self):
        # Extended Euclidean algorithm in Q[X]
        def trim(p):
            p = list(p)
            while p and p[-1] == 0:
                p.pop()
            return p
        def pdiv(a, b):
            a = trim(a); b = trim(b)
            if len(a) < len(b):
                return [], a
            q = [Fraction(0)] * (len(a) - len(b) + 1)
            for i in range(len(a) - len(b), -1, -1):
                c = a[i + len(b) - 1] / b[-1]
                q[i] = c
                for j in range(len(b)):
                    a[i + j] -= c * b[j]
            return trim(q), trim(a)
        def pmul(a, b):
            if not a or not b:
                return []
            out = [Fraction(0)] * (len(a) + len(b) - 1)
            for i, x in enumerate(a):
                for j, y in enumerate(b):
                    out[i + j] += x * y
            return trim(out)
        def psub(a, b):
            n = max(len(a), len(b))
            out = [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)]
            return trim(out)
        r0, r1 = trim(self.mod), trim(self.c)
        t0, t1 = [], [Fraction(1)]
        while r1:
            q, r2 = pdiv(r0, r1)
            t2 = psub(t0, pmul(q, t1))
            r0, r1, t0, t1 = r1, r2, t1, t2
        assert len(r0) == 1 and r0[0] != 0
        sc = r0[0]
        return NumFieldElem([x / sc for x in t0], self.mod)

    def eval_acb(self, root):
        acc = acb(0)
        rp = acb(1)
        for x in self.c:
            acc += acb(to_fmpq(x)) * rp
            rp *= root
        return acc


def solve_orbit_exact(target_q, basis_vecs_nf, mod, roots_acb, e_list):
    """Given a rational vector target_q[0..M-1] inside the Q-span of
    {sigma(v_e) : e in e_list, sigma embedding of Q[X]/(mod)}, solve for
    the exact algebraic coordinates lambda_e in Q[X]/(mod) such that
        sum_e Tr(lambda_e * v_e) == target_q
    (equivalently target_q == sum_{e, sigma} sigma(lambda_e) * sigma(v_e)).
    Check EXACT equality on ALL entries 0..M-1!
    Return exact rational upper bound on sum_{e, sigma} |sigma(lambda_e)| / e^2.
    """
    d = len(mod) - 1
    ne = len(e_list)
    nvars = d * ne
    M = len(target_q)
    # Build trace basis vectors: for e_idx and power p in 0..d-1, vec = Tr(X^p * v_{e_idx})
    def trace_of(elem):
        # Tr(elem) = sum_{sigma} sigma(elem) computed via Newton power sums of mod
        # For our even polynomials (t^2+2 and a^4+2272a^2+541696): compute exact rational
        # trace from companion matrix!
        tr = Fraction(0)
        # Companion matrix C of mod: C[i+1, i]=1, C[i, d-1]=-mod[i]
        # Sum of traces of X^j: just precompute!
        for j in range(d):
            if elem.c[j] != 0:
                tr += elem.c[j] * power_sums[j]
        return tr

    # Exact Newton power sums p_0..p_{2d-2} of monic polynomial mod(X) = X^d + sum_{i=0}^{d-1} mod[i] X^i
    # e_m = (-1)^m mod[d - m]
    e_sym = [Fraction(1)] + [((-1) ** m) * mod[d - m] for m in range(1, d + 1)]
    power_sums = [Fraction(d)]
    for m in range(1, d):
        s = sum(((-1) ** (j - 1)) * e_sym[j] * power_sums[m - j] for j in range(1, m))
        s += ((-1) ** (m - 1)) * m * e_sym[m]
        power_sums.append(s)

    trace_cols = []
    for ei in range(ne):
        for p in range(d):
            xp = NumFieldElem([0] * p + [1], mod)
            col = [trace_of(xp * basis_vecs_nf[ei][n]) for n in range(M)]
            trace_cols.append(col)

    rk, piv_rows = exact_rank_and_pivots(trace_cols, M)
    assert rk == nvars, f"Orbit trace basis rank {rk} != {nvars}"
    A = fmpq_mat([[to_fmpq(trace_cols[j][r]) for j in range(nvars)] for r in piv_rows])
    b = fmpq_mat(nvars, 1, [to_fmpq(target_q[r]) for r in piv_rows])
    sol = A.solve(b)
    lam_nf = []
    for ei in range(ne):
        coeffs = [to_frac(sol[ei * d + p, 0]) for p in range(d)]
        lam_nf.append(NumFieldElem(coeffs, mod))

    # EXACT ZERO-RESIDUAL CHECK ON ALL M COEFFICIENTS (covers beyond Sturm bound 40)!
    for n in range(M):
        pred = sum(trace_of(lam_nf[ei] * basis_vecs_nf[ei][n]) for ei in range(ne))
        assert pred == target_q[n], f"Exact orbit reconstruction failed at n={n+1}: {pred} != {target_q[n]}"

    # Outward-rounded Arb bound on sum_{e, sigma} |sigma(lambda_e)| / e^2
    cw_arb = arb(0)
    for ei, e in enumerate(e_list):
        inv_e2 = arb(to_fmpq(Fraction(1, e * e)))
        for rt in roots_acb:
            cw_arb += abs(lam_nf[ei].eval_acb(rt)) * inv_e2
    return lam_nf, cw_arb


# ---------- exact Eisenstein uniform lower bound ----------

def exact_eis_floor(eis_coeffs, eis_names):
    """Prove eis(n) >= c_E * n^4 for ALL n >= 1 with exact rational c_E > 0.

    Factorization for n = 2^a * 3^b * u (gcd(u, 6) = 1):
        eis(n) = n^4 * S(u) * F(a, b, chi_{-3}(u), chi_{-4}(u)),
    where S(u) = sum_{w|u} chi_{-3}(w) w^{-4} >= prod_{p>=5}(1 - p^{-4}) >= 191/192.
    We check all a in {0..7}, b in {0..2}, s3, s4 in {+1,-1} exactly, and bound:
      - the tail b >= 3 (both parities of b): 3^{-4b} <= 3^{-12};
      - the tail a >= 8 (both parities of a): |f2(a,v) - lim| <= 16^{v-8} / 17.
    """
    # Verify coefficients of each type
    e1 = {}
    em = {}
    e_m4_12 = Fraction(0)
    e_12_m4 = Fraction(0)
    for c, (typ, m) in zip(eis_coeffs, eis_names):
        if typ == "E_1_m3":
            e1[m] = c
        elif typ == "E_m3_1":
            em[m] = c
        elif typ == "E_m4_12":
            e_m4_12 = c
        elif typ == "E_12_m4":
            e_12_m4 = c
        else:
            raise ValueError(typ)

    def f2_e1(a, v):
        if v > a:
            return Fraction(0)
        return sum(Fraction(chi_m3(2 ** (a - v - i)), 16 ** i) for i in range(a - v + 1))

    def f2_em(a, v):
        if v > a:
            return Fraction(0)
        return sum(Fraction(chi_m3(2 ** i), 16 ** i) for i in range(a - v + 1))

    min_F = None
    min_case = None
    # Finite exact check: a in 0..7, b in 0..2, plus b>=3 tail (parities even/odd)
    b_tail_fac = Fraction(1, 3 ** 12)
    for a in range(8):
        # Compute per-a exact sums for E_1_m3 and E_m3_1
        A_e1 = sum(e1[m] * Fraction(1, m ** 4) * f2_e1(a, v) for v, m in enumerate([1, 2, 4, 8, 16]))
        A_em = sum(em[m] * Fraction(1, m ** 4) * f2_em(a, v) for v, m in enumerate([1, 2, 4, 8, 16]))
        for s3 in (1, -1):
            for s4 in (1, -1):
                s12 = s3 * s4
                # Exact b in {0, 1, 2}
                for b in (0, 1, 2):
                    val = A_em + A_e1 * Fraction(1, 3 ** (4 * b)) * s3
                    if a == 0:
                        val += e_m4_12 * Fraction((-1) ** b, 3 ** (4 * b)) * s12 + e_12_m4 * ((-1) ** b) * s4
                    if min_F is None or val < min_F:
                        min_F = val; min_case = (a, b, s3, s4)
                # Tail b >= 3 (both parities)
                for b_par in (1, -1):
                    base = A_em + (e_12_m4 * b_par * s4 if a == 0 else 0)
                    err = abs(A_e1) * b_tail_fac + (abs(e_m4_12) * b_tail_fac if a == 0 else 0)
                    val = base - err
                    if min_F is None or val < min_F:
                        min_F = val; min_case = (a, f">=3(p={b_par:+d})", s3, s4)

    # Tail a >= 8 (both parities of a; here e_m4_12 and e_12_m4 vanish identically!)
    # For a >= 8 and v in 0..4:
    #   f2_em(a, v) = (16/17)*(1 - (-1/16)^{a-v+1}) => |diff from 16/17| <= (16/17) * 16^{v-9} = 16^{v-8}/17
    #   f2_e1(a, v) = (-1)^{a-v} * f2_em(a, v)
    lim_em = sum(em[m] * Fraction(1, m ** 4) for m in [1, 2, 4, 8, 16]) * Fraction(16, 17)
    err_em = sum(abs(em[m]) * Fraction(1, m ** 4) * Fraction(16 ** v, 17 * (16 ** 8)) for v, m in enumerate([1, 2, 4, 8, 16]))
    for a_par in (1, -1):
        lim_e1 = sum(e1[m] * Fraction(1, m ** 4) * (a_par * ((-1) ** v)) for v, m in enumerate([1, 2, 4, 8, 16])) * Fraction(16, 17)
        err_e1 = sum(abs(e1[m]) * Fraction(1, m ** 4) * Fraction(16 ** v, 17 * (16 ** 8)) for v, m in enumerate([1, 2, 4, 8, 16]))
        for s3 in (1, -1):
            for b in (0, 1, 2):
                f3 = Fraction(1, 3 ** (4 * b))
                val = (lim_em - err_em) + lim_e1 * f3 * s3 - err_e1 * f3
                if val < min_F:
                    min_F = val; min_case = (f">=8(p={a_par:+d})", b, s3, "any")
            # b >= 3 tail
            val = (lim_em - err_em) - (abs(lim_e1) + err_e1) * b_tail_fac
            if val < min_F:
                min_F = val; min_case = (f">=8(p={a_par:+d})", ">=3", s3, "any")

    assert min_F > 0, f"Non-positive Eisenstein floor: {min_F} at {min_case}"
    # S(u) >= prod_{p>=5} (1 - p^{-4}) >= 1 - sum_{m>=5} m^{-4} >= 1 - int_4^infty x^{-4} dx = 191/192
    c_E = min_F * Fraction(191, 192)
    return c_E, min_F, min_case


def frac_floor_sci(fr, digits=10):
    """Format positive exact Fraction rounded strictly downward in scientific notation."""
    assert isinstance(fr, Fraction) and fr > 0
    prec = max(120, len(str(fr.numerator)) + len(str(fr.denominator)) + digits + 20)
    with localcontext() as c:
        c.prec = prec
        d = Decimal(fr.numerator) / Decimal(fr.denominator)
        exp = d.adjusted()
        scale = Decimal(10) ** (exp - digits)
        mant = (d / Decimal(10) ** exp).quantize(Decimal(10) ** (-digits), rounding=ROUND_FLOOR)
        out = mant * (Decimal(10) ** exp)
    assert Fraction(out) <= fr
    return f"{mant:.{digits}f}e{exp:+03d}"


def main():
    t0 = time.time()
    here = pathlib.Path(__file__).resolve().parent
    cert = json.loads((here / "certificate.json").read_text())
    assert cert["dimension"] == 10 and cert["weight"] == 5 and cert["level"] == 48 and cert["T"] == 7

    # 1. Verify exact Cohen-Oesterle dimensions for M in {3, 6, 12, 24, 48}
    dims = {}
    for lvl in (3, 6, 12, 24, 48):
        dm, de, ds, idx = check_dim_formula(lvl, K, 3)
        dims[lvl] = (dm, de, ds, idx)
    assert dims[3][:3] == (2, 2, 0), f"dim S_5(3) != 0: {dims[3]}"
    assert dims[6][:3] == (6, 4, 2)
    assert dims[12][:3] == (11, 6, 5)
    assert dims[24][:3] == (20, 8, 12)
    assert dims[48][:3] == (38, 12, 26)
    sturm_bound = (K * dims[48][3]) // 12  # 5 * 96 / 12 = 40 (since chi_{-3}^2 = 1 => f^2 in M_10(Gamma_0(48)))
    assert sturm_bound == 40
    print(f"[1/7] Cohen-Oesterle dimensions OK (dim M_5(48)=38, E=12, S=26; dim S_5(3)=0; Sturm bound={sturm_bound})")

    # 2. Validate ALL eta-quotient specs (levels 6, 12, 24, 48) via Ligozat criteria
    eta_48 = [{int(d): int(r) for d, r in spec.items()} for spec in cert["eta_basis_48"]]
    eta_6 = [{int(d): int(r) for d, r in spec.items()} for spec in cert["eta_basis_6"]]
    eta_12 = [{int(d): int(r) for d, r in spec.items()} for spec in cert["eta_basis_12"]]
    eta_24 = [{int(d): int(r) for d, r in spec.items()} for spec in cert["eta_basis_24"]]
    assert len(eta_48) == 26 and len(eta_6) == 2 and len(eta_12) == 5 and len(eta_24) == 12
    for rd in eta_48:
        check_eta_spec(rd, 48)
    for rd in eta_6:
        check_eta_spec(rd, 6)
    for rd in eta_12:
        check_eta_spec(rd, 12)
    for rd in eta_24:
        check_eta_spec(rd, 24)

    # 3. Build Eisenstein sieve & eta-quotient q-expansions to M_SCAN = 5400
    # Cross-check fast fmpz_poly expansion against schoolbook product on 0..120 for ALL 26 eta-quotients!
    sig0, s_1_m3, s_m3_1, s_m4_12, s_12_m4 = eis_sieve(M_SCAN)
    e_1_m3_0 = Fraction(1, 3)  # L(-4, chi_{-3}) / 2 = (-B_{5, chi_{-3}}/5)/2 = 1/3
    # Independently verify B_{5, chi_{-3}} = 3^4 * (B_5(1/3) - B_5(2/3))!
    # B_5(x) = x^5 - 5/2 x^4 + 5/3 x^3 - 1/6 x
    def B5(x):
        return x**5 - Fraction(5, 2)*x**4 + Fraction(5, 3)*x**3 - Fraction(1, 6)*x
    B5_m3 = (3 ** 4) * (B5(Fraction(1, 3)) - B5(Fraction(2, 3)))
    assert (-B5_m3 / 5) / 2 == e_1_m3_0

    eis_names = [(t, int(m)) for t, m in cert["eisenstein_basis_48"]]
    assert len(eis_names) == 12
    # Store raw integer arrays (n>=1) plus exact rational scaling factor & n=0 term
    B_scale = []
    B_raw = []
    B_c0 = []
    Bt_scale = []
    Bt_raw = []
    Bt_c0 = []
    for typ, m in eis_names:
        if typ == "E_1_m3":
            mp = 16 // m
            B_scale.append(Fraction(1)); B_raw.append(stretch_list(s_1_m3, m, M_SCAN)); B_c0.append(e_1_m3_0)
            Bt_scale.append(Fraction(9 * 1024, m ** 5)); Bt_raw.append(stretch_list(s_m3_1, mp, M_SCAN)); Bt_c0.append(Fraction(0))
        elif typ == "E_m3_1":
            mp = 16 // m
            B_scale.append(Fraction(1)); B_raw.append(stretch_list(s_m3_1, m, M_SCAN)); B_c0.append(Fraction(0))
            Bt_scale.append(Fraction(1024, 9 * m ** 5)); Bt_raw.append(stretch_list(s_1_m3, mp, M_SCAN)); Bt_c0.append(Fraction(1024, 9 * m ** 5) * e_1_m3_0)
        elif typ == "E_m4_12":
            B_scale.append(Fraction(1)); B_raw.append(s_m4_12); B_c0.append(Fraction(0))
            Bt_scale.append(Fraction(9)); Bt_raw.append(s_12_m4); Bt_c0.append(Fraction(0))
        elif typ == "E_12_m4":
            B_scale.append(Fraction(1)); B_raw.append(s_12_m4); B_c0.append(Fraction(0))
            Bt_scale.append(Fraction(1, 9)); Bt_raw.append(s_m4_12); Bt_c0.append(Fraction(0))
        else:
            raise ValueError(typ)

    for rd in eta_48:
        g_fast = eta_qexp_fast(rd, M_SCAN)
        assert g_fast[:121] == eta_qexp_schoolbook(rd, 120)
        rd_dual = {N // d: v for d, v in rd.items()}
        gt_fast = eta_qexp_fast(rd_dual, M_SCAN)
        assert gt_fast[:121] == eta_qexp_schoolbook(rd_dual, 120)
        fac = eta_dual_factor(rd)
        B_scale.append(Fraction(1)); B_raw.append(g_fast); B_c0.append(Fraction(g_fast[0]))
        Bt_scale.append(fac); Bt_raw.append(gt_fast); Bt_c0.append(fac * gt_fast[0])

    def get_B(j, n):
        return B_c0[j] if n == 0 else B_scale[j] * B_raw[j][n]

    def get_Bt(j, n):
        return Bt_c0[j] if n == 0 else Bt_scale[j] * Bt_raw[j][n]

    # Verify exact rank = 38 on 0 <= n <= 40 (Sturm bound!)
    rk48, piv_rows48 = exact_rank_and_pivots([[get_B(j, n) for n in range(100)] for j in range(38)], 100)
    assert rk48 == 38 and max(piv_rows48) <= sturm_bound
    # Independent Arb check of Fricke transform w_48 at z = i/sqrt(48) on all 38 basis elements!
    q_chk = (-2 * arb.pi() / arb(48).sqrt()).exp()
    max_w_err = arb(0)
    for j in range(38):
        sg = arb(0); sgt = arb(0); qp = arb(1)
        for n in range(140):
            sg += arb(to_fmpq(get_B(j, n))) * qp
            sgt += arb(to_fmpq(get_Bt(j, n))) * qp
            qp *= q_chk
        err = abs(sg - sgt) / max(arb(1), abs(sgt))
        if err > max_w_err:
            max_w_err = err
        assert err < arb("1e-35"), f"Fricke numerical sanity check failed on basis {j}: {err}"
    print(f"[2/7] All 38 basis elements valid, rank=38 (max piv={max(piv_rows48)}), w_48 check err <= {float(max_w_err.upper()):.2e}")

    # Verify sublevel bases (levels 6, 12, 24) have exact full rank!
    def build_sublevel_basis(lvl, eta_list, M_sub=65):
        cols = []
        for m in divisors(lvl // 3):
            cols.append([e_1_m3_0] + stretch_list(s_1_m3, m, M_sub)[1:])
            cols.append([Fraction(0)] + stretch_list(s_m3_1, m, M_sub)[1:])
        for rd in eta_list:
            cols.append([Fraction(x) for x in eta_qexp_schoolbook(rd, M_sub)])
        return cols

    sub6 = build_sublevel_basis(6, eta_6)
    sub12 = build_sublevel_basis(12, eta_12)
    sub24 = build_sublevel_basis(24, eta_24)
    assert exact_rank_and_pivots(sub6, 65)[0] == 6
    assert exact_rank_and_pivots(sub12, 65)[0] == 11
    assert exact_rank_and_pivots(sub24, 65)[0] == 20

    # 4. Exact rational solution x, initial conditions, and certified lower bound on Delta_LP(10)
    x = [Fraction(s) for s in cert["x_exact"]]
    assert len(x) == 38
    a0 = sum(x[j] * get_B(j, 0) for j in range(38))
    assert a0 == 1, f"a_0 = {a0} != 1"
    for n in range(1, T):
        an = sum(x[j] * get_B(j, n) for j in range(38))
        assert an == 0, f"a_{n} = {an} != 0"
    b0 = sum(x[j] * get_Bt(j, 0) for j in range(38))
    assert b0 > 0
    # Center density lower bound: b0 * (2/sqrt(48))^5 * (sqrt(7)/2)^10 = 16807 * b0 / (294912 * sqrt(3))
    cd_arb = arb(to_fmpq(b0)) * arb(7 ** 5) / (arb(294912) * arb(3).sqrt())
    dens_arb = cd_arb * (arb.pi() ** 5) / arb(120)
    cdls_upper = Fraction(cert["reference_upper_bound"]["delta3_plus_density_upper"])
    cdls_arb = arb(to_fmpq(cdls_upper))
    assert (dens_arb > cdls_arb), f"Failed to beat 3-point bound: {dens_arb} vs {cdls_arb}"
    margin_arb = dens_arb - cdls_arb
    ratio_arb = dens_arb / cdls_arb
    cdls_cd_arb = cdls_arb * arb(120) / (arb.pi() ** 5)
    epi_cd = Fraction(cert["prior_best_dual_bound"]["center_density_lower"])
    epi_arb = arb(to_fmpq(epi_cd))
    assert (cd_arb > epi_arb), f"Failed to beat arXiv:2610.24944 bound: {cd_arb} vs {epi_arb}"
    epi_gain_arb = cd_arb - epi_arb
    epi_ratio_arb = cd_arb / epi_arb
    cd_lo = arb_lower_frac(cd_arb)
    dens_lo = arb_lower_frac(dens_arb)
    margin_lo = arb_lower_frac(margin_arb)
    ratio_lo = arb_lower_frac(ratio_arb)
    epi_gain_lo = arb_lower_frac(epi_gain_arb)
    epi_ratio_lo = arb_lower_frac(epi_ratio_arb)
    cd_margin_lo = arb_lower_frac(cd_arb - cdls_cd_arb)
    print(f"[3/7] Exact a_0=1, a_1..a_6=0, b_0={frac_floor_str(b0, 15)} ({len(str(b0.numerator))}/{len(str(b0.denominator))} digits)")
    print(f"      delta_LP(10) > {frac_floor_str(cd_lo, 15)}, Delta_LP(10) > {frac_floor_str(dens_lo, 15)} > {float(cdls_upper):.6f}")
    print(f"      vs CDLS 2022: density margin > {frac_floor_str(margin_lo, 12)}, ratio > {frac_floor_str(ratio_lo, 10)}, cd margin > {frac_floor_str(cd_margin_lo, 12)}")
    print(f"      vs arXiv:2610.24944 ({frac_floor_str(epi_cd, 12)}): cd gain > {frac_floor_str(epi_gain_lo, 12)}, ratio > {frac_floor_str(epi_ratio_lo, 10)}")

    # 5. Exact Hecke operators T_5, T_7 (verified on 0..100, > Sturm bound 40) and E_5 + S_5 split
    A_piv = fmpq_mat([[to_fmpq(get_B(j, n)) for j in range(38)] for n in piv_rows48])

    def hecke_mat(p):
        cp = chi_m3(p); p4 = p ** 4
        rhs = fmpq_mat([[
            to_fmpq(get_B(j, p * n) + (cp * p4 * get_B(j, n // p) if n % p == 0 else 0))
            for j in range(38)
        ] for n in piv_rows48])
        Tm = A_piv.solve(rhs)
        # Verify on ALL 0 <= n <= 100 (2.5x Sturm bound!)
        for j in range(38):
            for n in range(101):
                lhs = get_B(j, p * n) + (cp * p4 * get_B(j, n // p) if n % p == 0 else 0)
                rhs_val = sum(to_frac(Tm[i, j]) * get_B(i, n) for i in range(38))
                assert lhs == rhs_val, f"T_{p} check failed at j={j}, n={n}"
        return Tm

    T5 = hecke_mat(5)
    T7 = hecke_mat(7)
    # Verify T_5(E_j) = ±624 E_j for all 12 Eisenstein series
    for j in range(12):
        expected = -624 if eis_names[j][0] in ("E_1_m3", "E_m4_12") else 624
        for i in range(38):
            assert T5[i, j] == fmpq(expected if i == j else 0)
    # S_5 = im(T_5^2 - 624^2 I) (rank 26, since every cusp eigenvalue satisfies |lambda| <= 50 < 624)
    I38 = fmpq_mat(38, 38, [fmpq(1 if i == j else 0) for i in range(38) for j in range(38)])
    Q_eis = T5 * T5 - fmpq(624 * 624) * I38
    Q_rref, rk_Q = Q_eis.rref()
    assert rk_Q == 26
    piv_cols = [next(j for j in range(38) if Q_rref[r, j] != 0) for r in range(26)]
    M_ES = fmpq_mat(38, 38)
    for i in range(38):
        for j in range(12):
            M_ES[i, j] = fmpq(1 if i == j else 0)
        for j in range(26):
            M_ES[i, 12 + j] = Q_eis[i, piv_cols[j]]
    M_ES_inv = M_ES.inv()

    # Exact w_48 matrix W (verified on 0 <= n <= 100)
    Bt_piv = fmpq_mat([[to_fmpq(get_Bt(j, n)) for j in range(38)] for n in piv_rows48])
    W = A_piv.solve(Bt_piv)
    assert W * W == I38, "Fricke involution check W^2 = I failed!"
    for j in range(38):
        for n in range(101):
            assert get_Bt(j, n) == sum(to_frac(W[i, j]) * get_B(i, n) for i in range(38))

    x_col = fmpq_mat(38, 1, [to_fmpq(c) for c in x])
    xt_col = W * x_col
    es_g = M_ES_inv * x_col
    es_gt = M_ES_inv * xt_col
    e_g = [to_frac(es_g[j, 0]) for j in range(12)]
    e_gt = [to_frac(es_gt[j, 0]) for j in range(12)]

    # 6. Exact uniform Eisenstein lower bounds c_E^(a), c_E^(b) > 0 for ALL n >= 1
    cE_a, minF_a, case_a = exact_eis_floor(e_g, eis_names)
    cE_b, minF_b, case_b = exact_eis_floor(e_gt, eis_names)
    print(f"[4/7] Exact E_5+S_5 split OK; exact Eisenstein floors: c_E(g) >= {frac_floor_sci(cE_a, 10)} at {case_a}, c_E(g~) >= {frac_floor_sci(cE_b, 10)} at {case_b}")

    # 7. Exact algebraic newform-lift decomposition of S_5(Gamma_0(48), chi_{-3})
    def restrict_S(Tm):
        Mt = M_ES_inv * Tm * M_ES
        return fmpq_mat(26, 26, [Mt[12 + i, 12 + j] for i in range(26) for j in range(26)])

    T5_S = restrict_S(T5)
    T7_S = restrict_S(T7)
    cp5_factors = sorted(((p, m) for p, m in T5_S.charpoly().factor()[1]), key=lambda pm: pm[0].degree())
    # Verify exact expected factor degrees (1, 2, 4) and polynomials
    f5_by_deg = {p.degree(): (p, m) for p, m in cp5_factors}
    assert sorted(f5_by_deg.keys()) == [1, 2, 4]
    p_B = f5_by_deg[2][0]  # x^2 + 288
    p_C = f5_by_deg[4][0]  # x^4 + 2272 x^2 + 541696
    assert [int(p_B[i]) for i in range(3)] == [288, 0, 1]
    assert [int(p_C[i]) for i in range(5)] == [541696, 0, 2272, 0, 1]

    M_NF = 60  # exceeds Sturm bound 40 by 1.5x!
    S_q = [[sum(to_frac(M_ES[i, 12 + a]) * get_B(i, n) for i in range(38)) for n in range(M_NF + 1)] for a in range(26)]

    def get_joint_space(p5, p7):
        k5 = nullspace_fmpq(poly_eval_mat(p5, T5_S))
        T7_sub = restrict_sub(T7_S, k5)
        k7_rel = nullspace_fmpq(poly_eval_mat(p7, T7_sub))
        return [[sum(v[j] * k5[j][i] for j in range(len(k5))) for i in range(26)] for v in k7_rel]

    def rref_q(vecs):
        Qm = fmpq_mat([[to_fmpq(sum(to_frac(v[a]) * S_q[a][n] for a in range(26))) for n in range(1, M_NF + 1)] for v in vecs])
        Qr, rk = Qm.rref()
        assert rk == len(vecs)
        return [[to_frac(Qr[i, n]) for n in range(M_NF)] for i in range(rk)]

    def mk_poly(cs):
        return fmpz_poly([fmpz(c) for c in cs])

    def in_span(vec60, sub_cols):
        # vec60 is list of length 60 (indices n=1..60); sub_cols has n=0..65
        mat_cols = sub_cols + [[Fraction(0)] + list(vec60)]
        rk_base = exact_rank_and_pivots(sub_cols, 61)[0]
        rk_ext = exact_rank_and_pivots(mat_cols, 61)[0]
        return rk_ext == rk_base

    # Orbit 1: f_A (level 12, Q, e=1,2,4) & f_A^tw (level 48, Q, e=1)
    rA = rref_q(get_joint_space(mk_poly([0, 1]), mk_poly([94, 1])))
    rAtw = rref_q(get_joint_space(mk_poly([0, 1]), mk_poly([-94, 1])))
    assert len(rA) == 3 and len(rAtw) == 1
    fA = rA[0]
    fAtw = rAtw[0]
    # Exact twist, U_2, U_3, multiplicativity on 1..60!
    assert fA[0] == 1 and fA[1] == 0 and fA[2] == 9 and fA[4] == 0 and fA[6] == -94
    assert all((fA[5 * n - 1] + (-625 * fA[n // 5 - 1] if n % 5 == 0 else 0)) == 0 for n in range(1, M_NF // 5 + 1))
    assert all((fA[7 * n - 1] + (2401 * fA[n // 7 - 1] if n % 7 == 0 else 0)) == -94 * fA[n - 1] for n in range(1, M_NF // 7 + 1))
    assert in_span(fA, sub12) and not in_span(fA, sub6)
    # Exact twist identity on 1..60 (> Sturm bound 40)
    assert all(fAtw[n - 1] == chi_m4(n) * fA[n - 1] for n in range(1, M_NF + 1))
    # Exact multiplicativity and U_2/U_3 relations on 1..60
    assert all(fA[2 * n - 1] == 0 for n in range(1, M_NF // 2 + 1))
    assert all(fA[3 * n - 1] == 9 * fA[n - 1] for n in range(1, M_NF // 3 + 1))
    assert all(fA[m * n - 1] == fA[m - 1] * fA[n - 1] for m in range(1, 10) for n in range(1, 10) if m * n <= M_NF and math.gcd(m, n) == 1)

    # Orbit 2: f_B (level 6, K_B = Q[t]/(t^2+2), e=1,2,4,8) & f_B^tw (level 48, K_B, e=1)
    rB = rref_q(get_joint_space(p_B, mk_poly([-26, 1])))
    rBtw = rref_q(get_joint_space(p_B, mk_poly([26, 1])))
    assert len(rB) == 8 and len(rBtw) == 2
    mod_B = (Fraction(2), Fraction(0), Fraction(1))  # t^2 + 2 = 0
    t_B = NumFieldElem([0, 1], mod_B)
    a2_B = -2 * t_B
    a3_B = NumFieldElem([-3, 6], mod_B)
    cs_B = [NumFieldElem([1], mod_B), a2_B, a3_B, a2_B * a2_B, a2_B * a3_B, a2_B * a2_B * a2_B, a2_B * a2_B * a3_B, a2_B * a2_B * a2_B * a2_B]
    fB = [sum((cs_B[r] * rB[r][n] for r in range(8)), NumFieldElem([0], mod_B)) for n in range(M_NF)]
    a3_Btw = -a3_B
    fBtw = [NumFieldElem([rBtw[0][n]], mod_B) + a3_Btw * rBtw[1][n] for n in range(M_NF)]
    # Check exact normalized a_1=1, |a2|^2 = 8 < 16, |a3|^2 = 81, a5 = -12 t (a5^2 = -288), a7 = 26, and T_5/T_7 eigenrelations
    assert fB[0] == 1 and fB[1] == a2_B and fB[2] == a3_B
    assert a2_B * (-a2_B) == 8 and a3_B * NumFieldElem([-3, -6], mod_B) == 81
    assert fB[4] == -12 * t_B and fB[6] == 26
    assert all((fB[5 * n - 1] + (-625 * fB[n // 5 - 1] if n % 5 == 0 else NumFieldElem([0], mod_B))) == (-12 * t_B) * fB[n - 1] for n in range(1, M_NF // 5 + 1))
    assert all((fB[7 * n - 1] + (2401 * fB[n // 7 - 1] if n % 7 == 0 else NumFieldElem([0], mod_B))) == 26 * fB[n - 1] for n in range(1, M_NF // 7 + 1))
    # Check both Q-components (re, im) of f_B lie in S_5(6)!
    assert in_span([x.c[0] for x in fB], sub6) and in_span([x.c[1] for x in fB], sub6)
    # Exact twist, U_2, U_3, multiplicativity on 1..60!
    assert all(fBtw[n - 1] == chi_m4(n) * fB[n - 1] for n in range(1, M_NF + 1))
    assert all(fB[2 * n - 1] == a2_B * fB[n - 1] for n in range(1, M_NF // 2 + 1))
    assert all(fB[3 * n - 1] == a3_B * fB[n - 1] for n in range(1, M_NF // 3 + 1))
    assert all(fB[m * n - 1] == fB[m - 1] * fB[n - 1] for m in range(1, 10) for n in range(1, 10) if m * n <= M_NF and math.gcd(m, n) == 1)

    # Orbit 3: f_C (level 24, K_C = Q[a]/(a^4+2272a^2+541696), e=1,2) & f_C^tw (level 48, K_C, e=1)
    rC = rref_q(get_joint_space(p_C, mk_poly([-1836, -12, 1])))
    rCtw = rref_q(get_joint_space(p_C, mk_poly([-1836, 12, 1])))
    assert len(rC) == 8 and len(rCtw) == 4
    mod_C = (Fraction(541696), Fraction(0), Fraction(2272), Fraction(0), Fraction(1))
    a_C = NumFieldElem([0, 1], mod_C)
    a7_C = (a_C * a_C + 1256) * Fraction(1, 20)
    assert a7_C * a7_C - 12 * a7_C - 1836 == 0
    a3_C = (NumFieldElem([-48], mod_C) - 12 * a_C - 7 * a7_C) * (a_C - 46).inv()
    # Check |a3|^2 = a3(a)*a3(-a) = 81 identically in K_C!
    a3_C_conj = NumFieldElem([a3_C.c[0], -a3_C.c[1], a3_C.c[2], -a3_C.c[3]], mod_C)
    assert a3_C * a3_C_conj == 81
    cs_C = [NumFieldElem([1], mod_C), a3_C, a_C, a7_C]
    rows_C = [0, 2, 3, 5]
    fC = [sum((cs_C[i] * rC[rows_C[i]][n] for i in range(4)), NumFieldElem([0], mod_C)) for n in range(M_NF)]
    cs_Ctw = [NumFieldElem([1], mod_C), -a3_C, a_C, -a7_C]
    fCtw = [sum((cs_Ctw[i] * rCtw[i][n] for i in range(4)), NumFieldElem([0], mod_C)) for n in range(M_NF)]
    # Check exact normalized a_1=1, a_2=0, a_3=a3_C, a_5=a_C, a_7=a7_C, and T_5/T_7 eigenrelations
    assert fC[0] == 1 and fC[1] == 0 and fC[2] == a3_C and fC[4] == a_C and fC[6] == a7_C
    assert all((fC[5 * n - 1] + (-625 * fC[n // 5 - 1] if n % 5 == 0 else NumFieldElem([0], mod_C))) == a_C * fC[n - 1] for n in range(1, M_NF // 5 + 1))
    assert all((fC[7 * n - 1] + (2401 * fC[n // 7 - 1] if n % 7 == 0 else NumFieldElem([0], mod_C))) == a7_C * fC[n - 1] for n in range(1, M_NF // 7 + 1))
    # Check ALL 4 Q-components of f_C lie in S_5(24) (and not all in S_5(12))!
    assert all(in_span([x.c[d] for x in fC], sub24) for d in range(4))
    assert not all(in_span([x.c[d] for x in fC], sub12) for d in range(4))
    # Exact twist, a_2 = 0, U_3, multiplicativity on 1..60!
    assert all(fCtw[n - 1] == chi_m4(n) * fC[n - 1] for n in range(1, M_NF + 1))
    assert all(fC[2 * n - 1] == 0 for n in range(1, M_NF // 2 + 1))
    assert all(fC[3 * n - 1] == a3_C * fC[n - 1] for n in range(1, M_NF // 3 + 1))
    assert all(fC[m * n - 1] == fC[m - 1] * fC[n - 1] for m in range(1, 10) for n in range(1, 10) if m * n <= M_NF and math.gcd(m, n) == 1)

    # Certified 256-bit Arb enclosures of all roots of mod_B and mod_C (disjoint + exact zero-containment!)
    sq2 = arb(2).sqrt()
    roots_B = [acb(0, 1) * sq2, acb(0, -1) * sq2]
    assert roots_B[0].overlaps(roots_B[1]) is False
    for rt in roots_B:
        assert (rt * rt + 2).contains(0)
    sq13 = arb(13).sqrt()
    roots_C = []
    for s13 in (1, -1):
        rad = (arb(1136) - s13 * arb(240) * sq13).sqrt()
        for sr in (1, -1):
            rt = acb(0, 1) * sr * rad
            val = rt ** 4 + 2272 * (rt ** 2) + 541696
            assert val.contains(0)
            roots_C.append(rt)
    for i in range(4):
        for j in range(i + 1, 4):
            assert not roots_C[i].overlaps(roots_C[j])
    # Also verify Deligne bound |a_p| <= 2 p^2 on p in {5, 7, 11, 13} for all embeddings!
    for p in (5, 7, 11, 13):
        lim = arb(2 * p * p)
        assert abs(fA[p - 1]) <= 2 * p * p
        for rt in roots_B:
            assert abs(fB[p - 1].eval_acb(rt)) < lim
        for rt in roots_C:
            assert abs(fC[p - 1].eval_acb(rt)) < lim

    # Build lift arrays for each orbit on n = 1..60
    def lift_q(vec, e):
        out = [Fraction(0)] * M_NF
        for n in range(1, M_NF // e + 1):
            out[e * n - 1] = vec[n - 1]
        return out

    def lift_nf(vec, e, mod):
        out = [NumFieldElem([0], mod)] * M_NF
        for n in range(1, M_NF // e + 1):
            out[e * n - 1] = vec[n - 1]
        return out

    mod_Q = (Fraction(0), Fraction(1))  # not used directly; handle orbit 1 with degree-1 mod
    # Build exact projections of g_cusp and g_tilde_cusp onto V_1..V_6!
    # Basis of S_5 = concatenation of the 6 eigenspaces (total 26 vectors of length 26)
    V_bases = [
        get_joint_space(mk_poly([0, 1]), mk_poly([-94, 1])),   # fAtw (1)
        get_joint_space(mk_poly([0, 1]), mk_poly([94, 1])),    # fA   (3)
        get_joint_space(p_B, mk_poly([26, 1])),                # fBtw (2)
        get_joint_space(p_B, mk_poly([-26, 1])),               # fB   (8)
        get_joint_space(p_C, mk_poly([-1836, 12, 1])),         # fCtw (4)
        get_joint_space(p_C, mk_poly([-1836, -12, 1])),        # fC   (8)
    ]
    assert [len(v) for v in V_bases] == [1, 3, 2, 8, 4, 8]
    all_V = [vec for grp in V_bases for vec in grp]
    M_V = fmpq_mat([[all_V[j][i] for j in range(26)] for i in range(26)])
    M_V_inv = M_V.inv()

    def certify_Cw(label, es_col):
        s_vec = fmpq_mat(26, 1, [es_col[12 + a, 0] for a in range(26)])
        coords = M_V_inv * s_vec
        # Reconstruct each orbit's exact rational q-vector on 1..60
        off = 0
        orbit_q = []
        for grp in V_bases:
            m = len(grp)
            qvec = [
                sum(to_frac(coords[off + j, 0]) * sum(to_frac(grp[j][a]) * S_q[a][n] for a in range(26)) for j in range(m))
                for n in range(1, M_NF + 1)
            ]
            orbit_q.append(qvec)
            off += m
        # Verify sum of orbit q-vectors equals full cusp part identically on 1..60!
        for n in range(1, M_NF + 1):
            full_cusp = sum(to_frac(es_col[12 + a, 0]) * S_q[a][n] for a in range(26))
            assert sum(ov[n - 1] for ov in orbit_q) == full_cusp

        cw_total = arb(0)
        # Orbit 0: fAtw (e=1)
        lam0 = orbit_q[0][0]
        assert all(orbit_q[0][n] == lam0 * fAtw[n] for n in range(M_NF))
        cw_total += abs(arb(to_fmpq(lam0)))
        # Orbit 1: fA (e=1,2,4)
        lA_cols = [lift_q(fA, e) for e in (1, 2, 4)]
        A3 = fmpq_mat([[to_fmpq(lA_cols[j][r]) for j in range(3)] for r in (0, 1, 3)])
        b3 = fmpq_mat(3, 1, [to_fmpq(orbit_q[1][r]) for r in (0, 1, 3)])
        lA = [to_frac(A3.solve(b3)[j, 0]) for j in range(3)]
        assert all(sum(lA[j] * lA_cols[j][n] for j in range(3)) == orbit_q[1][n] for n in range(M_NF))
        for j, e in enumerate((1, 2, 4)):
            cw_total += abs(arb(to_fmpq(lA[j]))) / arb(e * e)
        # Orbit 2: fBtw (e=1)
        _, cw2 = solve_orbit_exact(orbit_q[2], [lift_nf(fBtw, 1, mod_B)], mod_B, roots_B, [1])
        cw_total += cw2
        # Orbit 3: fB (e=1,2,4,8)
        _, cw3 = solve_orbit_exact(orbit_q[3], [lift_nf(fB, e, mod_B) for e in (1, 2, 4, 8)], mod_B, roots_B, [1, 2, 4, 8])
        cw_total += cw3
        # Orbit 4: fCtw (e=1)
        _, cw4 = solve_orbit_exact(orbit_q[4], [lift_nf(fCtw, 1, mod_C)], mod_C, roots_C, [1])
        cw_total += cw4
        # Orbit 5: fC (e=1,2)
        _, cw5 = solve_orbit_exact(orbit_q[5], [lift_nf(fC, e, mod_C) for e in (1, 2)], mod_C, roots_C, [1, 2])
        cw_total += cw5

        return cw_total, arb_upper_frac(cw_total)

    cw_a_arb, cw_a_up = certify_Cw("g", es_g)
    cw_b_arb, cw_b_up = certify_Cw("g_tilde", es_gt)

    # Exact rational crossover n_0 such that for all n > n_0:
    #   c_E * n^4 > 2 * C_w_up * n^{5/2} >= C_w_up * sigma_0(n) * n^2
    # Equivalent (since c_E, C_w_up, n > 0):
    #   c_E^2 * n^3 > 4 * C_w_up^2
    def find_n0(cE, Cw_up):
        rhs = (4 * Cw_up * Cw_up) / (cE * cE)
        k_est = int(float(rhs) ** (1.0 / 3.0))
        while Fraction(k_est ** 3) <= rhs:
            k_est += 1
        while k_est > 1 and Fraction((k_est - 1) ** 3) > rhs:
            k_est -= 1
        assert Fraction(k_est ** 3) > rhs
        assert Fraction((k_est - 1) ** 3) <= rhs
        return k_est - 1  # need to check all n <= n0

    n0_a = find_n0(cE_a, cw_a_up)
    n0_b = find_n0(cE_b, cw_b_up)
    print(f"[5/7] Exact newform-lift reconstruction (dev=0 to n=60, Sturm=40) & Arb C_w OK:")
    print(f"      C_w(g)  <= {frac_ceil_str(cw_a_up, 12)}, n_0(g)  = {n0_a}")
    print(f"      C_w(g~) <= {frac_ceil_str(cw_b_up, 12)}, n_0(g~) = {n0_b}")

    # 8. Exact integer sign scan for 1 <= n <= M_SCAN = 5400, plus exact Eisenstein dominance for M_SCAN+1 <= n <= n_0!
    xa = [x[j] * B_scale[j] for j in range(38)]
    xb = [x[j] * Bt_scale[j] for j in range(38)]
    den_a = math.lcm(*(c.denominator for c in xa))
    den_b = math.lcm(*(c.denominator for c in xb))
    xa_int = [int(c * den_a) for c in xa]
    xb_int = [int(c * den_b) for c in xb]

    # Exact Eisenstein integer scalings (for cross-check against c_E and for n > M_SCAN)
    ea_den = math.lcm(*(c.denominator for c in e_g))
    eb_den = math.lcm(*(c.denominator for c in e_gt))
    ea_int = [int(c * ea_den) for c in e_g]
    eb_int = [int(c * eb_den) for c in e_gt]

    for n in range(1, M_SCAN + 1):
        an_num = sum(xa_int[j] * B_raw[j][n] for j in range(38))
        bn_num = sum(xb_int[j] * Bt_raw[j][n] for j in range(38))
        if n >= T:
            assert an_num >= 0, f"FAIL: a_{n} < 0"
        else:
            assert an_num == 0, f"FAIL: a_{n} != 0"
        assert bn_num >= 0, f"FAIL: b_{n} < 0"
        # Independent cross-check of exact uniform Eisenstein floor on 1..M_SCAN
        ae_num = sum(ea_int[j] * B_raw[j][n] for j in range(12))
        be_num = sum(eb_int[j] * B_raw[j][n] for j in range(12))
        assert Fraction(ae_num, ea_den) >= cE_a * (n ** 4), f"cE_a violated at n={n}"
        assert Fraction(be_num, eb_den) >= cE_b * (n ** 4), f"cE_b violated at n={n}"
    print(f"[6/7] Exact integer scan 1 <= n <= {M_SCAN}: all a_n >= 0 (n >= 7), all b_n >= 0, uniform c_E verified!")

    # Extend exact Eisenstein-over-Deligne check from M_SCAN + 1 up to max(n0_a, n0_b)!
    n_ext = max(n0_a, n0_b)
    if n_ext > M_SCAN:
        # Sieve only divisor sums for 1..n_ext
        sig0_e, e1_e, em_e, m412_e, d12m4_e = eis_sieve(n_ext)
        def eval_eis_int(e_ints, n):
            tot = 0
            for idx, m in enumerate((1, 2, 4, 8, 16)):
                if n % m == 0:
                    tot += e_ints[2 * idx] * e1_e[n // m] + e_ints[2 * idx + 1] * em_e[n // m]
            tot += e_ints[10] * m412_e[n] + e_ints[11] * d12m4_e[n]
            return tot
        # Exact rational check: eis(n) >= Cw_up * sigma_0(n) * n^2
        # Multiply by ea_den * cw_a_up.denominator to keep pure integer!
        cwa_n, cwa_d = cw_a_up.numerator, cw_a_up.denominator
        cwb_n, cwb_d = cw_b_up.numerator, cw_b_up.denominator
        for n in range(M_SCAN + 1, n0_a + 1):
            lhs = eval_eis_int(ea_int, n) * cwa_d
            rhs = ea_den * cwa_n * sig0_e[n] * (n * n)
            assert lhs >= rhs, f"g tail check failed at n={n}"
        for n in range(M_SCAN + 1, n0_b + 1):
            lhs = eval_eis_int(eb_int, n) * cwb_d
            rhs = eb_den * cwb_n * sig0_e[n] * (n * n)
            assert lhs >= rhs, f"g_tilde tail check failed at n={n}"
    print(f"[7/7] Exact tail dominance verified on {M_SCAN+1} <= n <= {n_ext} (and for all n > {n_ext} by c_E^2*n^3 > 4*C_w^2)!")

    # Final JSON summary
    summary = {
        "status": "VERIFIED",
        "pc": "PC-11296",
        "dimension": 10,
        "space": "M_5(Gamma_0(48), chi_{-3})",
        "dim_M": 38,
        "dim_E": 12,
        "dim_S": 26,
        "sturm_bound": sturm_bound,
        "T": T,
        "b0_approx": frac_floor_str(b0, 15),
        "b0_digits": f"{len(str(b0.numerator))}/{len(str(b0.denominator))}",
        "center_density_lower": frac_floor_str(cd_lo, 15),
        "density_lower": frac_floor_str(dens_lo, 15),
        "cdls_2022_density_upper": str(cdls_upper),
        "density_margin_lower": frac_floor_str(margin_lo, 12),
        "density_ratio_lower": frac_floor_str(ratio_lo, 10),
        "center_density_margin_vs_cdls_lower": frac_floor_str(cd_margin_lo, 12),
        "epi_2026_center_density_lower": frac_floor_str(epi_cd, 12),
        "center_density_gain_vs_epi_lower": frac_floor_str(epi_gain_lo, 12),
        "center_density_ratio_vs_epi_lower": frac_floor_str(epi_ratio_lo, 10),
        "cE_g_lower": frac_floor_sci(cE_a, 10),
        "cE_gtilde_lower": frac_floor_sci(cE_b, 10),
        "Cw_g_upper": frac_ceil_str(cw_a_up, 12),
        "Cw_gtilde_upper": frac_ceil_str(cw_b_up, 12),
        "n0_g": n0_a,
        "n0_gtilde": n0_b,
        "direct_exact_scan_max_n": M_SCAN,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
