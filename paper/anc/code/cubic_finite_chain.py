"""Exact chain for the finite sufficient test of the cubic note.

The finite sufficient test states that
at depth m >= 40 and weight cutoff T <= m^3, an inequality in rational
numbers implies C(m) > T. The arithmetic uses the Python standard library.

C(m) is nondecreasing in m: a depth-(m+1) collision satisfies every depth-m
row, so it is a depth-m collision of the same weight. Hence one passing test
at (m_i, T_i) gives C(m) > T_i for every m >= m_i. A chain of tests
(m_0, T_0), (m_1, T_1), ... proves C(m) > m^3/100 for every integer m in
[m_0, M] once floor((m_{i+1} - 1)^3/100) <= T_i for each i and the last T
covers M. The uniform theorem of the note covers m >= 2^100, so a chain from
m_0 to 2^100 - 1 proves C(m) > m^3/100 for all m >= m_0.

Logarithms are enclosed with the decimal module (ln is correctly rounded at
the context precision), widened by a margin far above one ulp. Everything
else is exact Fraction arithmetic. Floats are used only to choose parameters;
the certificate is the exact check.

Usage:
  python cubic_finite_chain.py chain [--start M0] [--target 2^100] [-o cert.json]
  python cubic_finite_chain.py verify cert.json
  python cubic_finite_chain.py onset            # heuristic: onset of the own-cutoff test
"""
import argparse
import decimal
import json
import math
import sys
from fractions import Fraction

PREC = 160
MARGIN = Fraction(1, 10 ** (PREC - 20))
PI_CONST = Fraction(125506, 100000)  # pi(x) < 1.25506 x / log x for x > 1 (Rosser-Schoenfeld)
TARGET = 2 ** 100  # uniform theorem: C(m) > m^3/100 for every m >= 2^100
CONST = Fraction(1, 100)


def ln_bounds(x):
    """Rational lo <= log(x) <= hi for a positive int or Fraction x whose numerator
    and denominator have at most 13000 bits (so each log is below 10^4)."""
    x = Fraction(x)
    if x <= 0:
        raise ValueError("log of a nonpositive number")
    if max(x.numerator.bit_length(), x.denominator.bit_length()) > 13000:
        raise ValueError("operand too large for the fixed error margin")
    ctx = decimal.Context(prec=PREC)
    v = ctx.subtract(ctx.ln(decimal.Decimal(x.numerator)), ctx.ln(decimal.Decimal(x.denominator)))
    # Two correctly rounded logs of size < 10^4 and one subtraction: error < 10^(5-PREC).
    f = Fraction(v)
    return f - MARGIN, f + MARGIN


def params(m):
    r = 2 * ((m - 1) // 2)
    n = r // 2 - 1
    c = Fraction(r + 1, 2)
    return r, n, c


def exact_lhs(m, T, ell, q):
    """Exact upper bound for the left side of eq:finite, or raise if a hypothesis fails.
    Returns (lhs, info). lhs = 0 when a_- > a_+ (the coarse bound alone excludes T)."""
    if m < 40 or not (1 <= T <= m ** 3):
        raise ValueError("need m >= 40 and 1 <= T <= m^3")
    r, n, c = params(m)
    if ell < 0 or q < 1 or 2 * q + 2 * ell > r - 1:
        raise ValueError("need ell >= 0, q >= 1, 2q + 2 ell <= r - 1")
    U = ln_bounds(16 * c * T)[1]  # rational U > log(16 c T)
    fl = math.floor(Fraction((2 * n) ** 2) / (U * U) - c)
    a_m = max(1, fl + 1)
    a_p = T // (m + 1)
    if a_m > a_p:
        return Fraction(0), {"a_minus": a_m, "a_plus": a_p, "excluded": True}
    Am, Ap = a_m + c, a_p + c
    p0 = 2 * ell + 3
    Lam = Fraction(r * (r * r - 1)) / (24 * Am * Am)
    if Lam >= 1:
        raise ValueError("Lambda_* >= 1")
    D = 4 * (2 * q) ** 3 * Lam ** (ell + 1) / (p0 * math.factorial(ell + 1) * (1 - Lam) ** 2)
    lo_a = ln_bounds(a_m + 1)[0]
    hi_m1 = ln_bounds(m - 1)[1]
    hi_TM = ln_bounds(T + m - 1)[1]
    lo_m = ln_bounds(m)[0]
    delta = (m - 1) * (lo_a - hi_m1) - PI_CONST * m * hi_TM / lo_m
    if delta <= 0:
        raise ValueError("diagonal lower bound delta <= 0")
    b = 2 * ln_bounds(T)[1]
    gam = b / delta
    V = max(Am * Am / a_m, Ap * Ap / a_p)
    lhs = D + 4 * gam * T * V / Fraction(q) ** 4 + 2 * gam * T * D / (p0 - 1) * (1 + c / a_m)
    return lhs, {"a_minus": a_m, "a_plus": a_p, "excluded": False}


def float_lhs(m, T, ell, q):
    """Float model of exact_lhs, used only to choose parameters. None if a hypothesis fails."""
    r, n, c = params(m)
    c = float(c)
    if q < 1 or 2 * q + 2 * ell > r - 1:
        return None
    U = math.log(16 * c * T) * (1 + 1e-12)
    a_m = max(1, math.floor((2 * n) ** 2 / U ** 2 - c) + 1)
    a_p = T // (m + 1)
    if a_m > a_p:
        return 0.0
    Am, Ap = a_m + c, a_p + c
    p0 = 2 * ell + 3
    Lam = r * (r * r - 1) / (24 * Am * Am)
    if Lam >= 1:
        return None
    lD = (math.log(4 * (2 * q) ** 3) + (ell + 1) * math.log(Lam)
          - math.log(p0) - math.lgamma(ell + 2) - 2 * math.log1p(-Lam))
    D = math.exp(lD)
    delta = (m - 1) * math.log((a_m + 1) / (m - 1)) - 1.25506 * m / math.log(m) * math.log(T + m - 1)
    if delta <= 0:
        return None
    gam = 2 * math.log(T) / delta
    V = max(Am * Am / a_m, Ap * Ap / a_p)
    return D + 4 * gam * T * V / q ** 4 + 2 * gam * T * D / (p0 - 1) * (1 + c / a_m)


def choose(m, T):
    """Float-optimal (value, ell, q): ell over a range, q near its maximum."""
    r, _, _ = params(m)
    best = (math.inf, None, None)
    for ell in range(0, min(200, (r - 3) // 2 + 1)):
        qmax = (r - 1 - 2 * ell) // 2
        for q in (qmax, qmax - 1, qmax - 2):
            v = float_lhs(m, T, ell, q)
            if v is not None and v < best[0]:
                best = (v, ell, q)
    return best


def cutoff(m):
    return int(CONST * m ** 3)  # floor(m^3/100); C(m) > this iff C(m) > m^3/100


def passes(m, T, slack=1e-3):
    v, ell, q = choose(m, T)
    return v < 1 - slack, ell, q


def chain(start, target, log=sys.stderr):
    steps = []
    m = start
    while True:
        ok, ell, q = passes(m, cutoff(m))
        if not ok:
            raise RuntimeError(f"test fails at m = {m}, T = floor(m^3/100)")
        # a large M with the test at (m, cutoff(M)) passing (heuristic search, not
        # certified optimal; the exact check below is the proof); cutoff(M) <= m^3 keeps T in range
        lo = m
        while lo < target - 1:
            cand = max(lo + 1, int(lo * 1.05))
            if cutoff(cand) > m ** 3 or not passes(m, cutoff(cand))[0]:
                hi = cand
                while hi - lo > 1:
                    mid = (lo + hi) // 2
                    if cutoff(mid) <= m ** 3 and passes(m, cutoff(mid))[0]:
                        lo = mid
                    else:
                        hi = mid
                break
            lo = cand
        M = lo
        T = cutoff(M)
        _, ell, q = choose(m, T)
        lhs, info = exact_lhs(m, T, ell, q)
        if not lhs < 1:
            raise RuntimeError(f"exact check fails at m = {m}, T = {T}")
        steps.append({"m": m, "T": T, "ell": ell, "q": q, "lhs_float": float(lhs),
                      "covers_to": M, "a_minus": info["a_minus"], "a_plus": info["a_plus"]})
        print(f"m = {m} (2^{math.log2(m):.3f}) T = floor(M^3/100), M = {M} "
              f"(x{M / m:.4f}) ell = {ell} q = {q} lhs = {float(lhs):.6f}", file=log, flush=True)
        if M >= target - 1:
            return steps
        m = M + 1


def verify(cert):
    steps = cert["steps"]
    start, target = cert["start"], cert["target"]
    if steps[0]["m"] != start:
        return False, "first step is not at the start"
    worst = Fraction(0)
    for i, s in enumerate(steps):
        m, T = s["m"], s["T"]
        lhs, _ = exact_lhs(m, T, s["ell"], s["q"])
        if not lhs < 1:
            return False, f"step {i}: lhs >= 1"
        worst = max(worst, lhs)
        end = steps[i + 1]["m"] - 1 if i + 1 < len(steps) else target - 1
        if i + 1 < len(steps) and steps[i + 1]["m"] <= m:
            return False, f"step {i + 1} does not advance"
        if cutoff(end) > T:  # every m in [m_i, end] needs floor(m^3/100) <= T_i
            return False, f"step {i}: T does not cover m up to {end}"
    return True, f"{len(steps)} exact tests pass, max lhs {float(worst):.6f}; " \
                 f"C(m) > m^3/100 for every m in [{start}, {target - 1}]"


def onset(lo=2 ** 16, hi=2 ** 18):
    """Heuristic onset in (lo, hi] of the own-cutoff test (T = floor(m^3/100)), by
    bisection with the float search. Bisection assumes one sign change, so the result
    is not certified minimal; the chain, not this, is the proof."""
    assert not passes(lo, cutoff(lo))[0] and passes(hi, cutoff(hi))[0]
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if passes(mid, cutoff(mid))[0]:
            hi = mid
        else:
            lo = mid
    return hi


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("chain")
    c.add_argument("--start", type=int, default=None, help="default: the float onset")
    c.add_argument("--target", type=int, default=TARGET)
    c.add_argument("-o", "--out", default=None)
    v = sub.add_parser("verify")
    v.add_argument("cert")
    sub.add_parser("onset")
    a = ap.parse_args()
    if a.cmd == "onset":
        m0 = onset()
        T0 = cutoff(m0)
        _, ell, q = choose(m0, T0)
        lhs, _ = exact_lhs(m0, T0, ell, q)
        print(f"float onset m0 = {m0}: exact lhs at (m0, floor(m0^3/100)) = {float(lhs):.6f}")
        v1 = choose(m0 - 1, cutoff(m0 - 1))[0]
        print(f"m0 - 1 = {m0 - 1}: best float lhs {v1:.6f} (fails)")
    elif a.cmd == "chain":
        start = a.start or onset()
        steps = chain(start, a.target)
        cert = {"description": "chain of exact finite tests (cubic note, prop:finite); "
                               "see cubic_finite_chain.py", "constant": "1/100",
                "start": start, "target": a.target, "steps": steps}
        ok, msg = verify(cert)
        print(msg if ok else "FAILED: " + msg)
        if a.out and ok:
            with open(a.out, "w") as f:
                json.dump(cert, f, indent=1)
            print("wrote", a.out)
        sys.exit(0 if ok else 1)
    else:
        with open(a.cert) as f:
            cert = json.load(f)
        ok, msg = verify(cert)
        print(msg if ok else "FAILED: " + msg)
        sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
