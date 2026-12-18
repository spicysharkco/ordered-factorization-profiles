#!/usr/bin/env python3
"""Exact checker for finite collision lower-bound certificates.

Python standard library only; exact integer arithmetic throughout. It never loads a stored
matrix: it rebuilds M_{m,E} itself by trial-division factorization.

What a successful run proves. Let E = T - m and let M be the integer matrix with columns
e = 1..E and rows (in this order)
  row 0: all ones; row 1: e; then for j = 1..m-1, for every prime p that divides some e+j
  with e in 1..E, in increasing p, the row (v_p(e+j))_e.
The verifier proves: there is NO nonzero integer vector h with M h = 0 and
(1/2) sum_e e|h_e| <= T. A depth-m collision of weight <= T would give such an h (reduce it to
disjoint supports: length >= m+1 forces every exponent <= T - m = E; h = lam - nu), so none
exists. Nothing else is claimed.

Certificate format (JSON, optionally gzip-compressed when the name ends in .gz):
  {"format", "m", "T", "E",
   "steps": [[q, L, [[row, coef], ...]], ...],   dual elimination, in order
   "final": {"kind": "empty"}                               no active column is left
          | {"kind": "fullrank", "prime": P}                M restricted to the active columns
                                                            has rank n modulo P
          | {"kind": "tree", "prime": P, "C": [...], "nodes": [...]}}   branching proof
Step (q, L, y): with A the current active set, w = sum_i y_i * row_i + L * e_q must satisfy
2T |w_e| < L e for all e in A (then every integer kernel vector of weight <= T that vanishes
outside A has h_q = 0); the step removes q from A.
Tree: C is a d x n integer matrix over the sorted active columns. Rows of M restricted to
the active columns, taken in increasing row index among rows with an active entry, are
M_A; together with C they have rank n mod P, which is checked at every zero-chain end.
A node {"k", "hi", "up", ["lo", "dn"], "kids", ["zero"]} splits on z_k = C_k . h with the
fixed values F of its path. A bound proof [D, mu, y] for the claim sig*z_k <= c has D > 0,
mu aligned with F, y aligned with M_A; f = D*sig*C_k - sum mu_j C_{F_j} + sum y_r M_A[r] and
beta = D*(c+1) - sum mu_j a_j must satisfy beta > 0 and 2T |f_e| < beta * e for all e.
Chain nodes (every fixed value so far is 0) carry no lower bound: negating h lets the first
nonzero z be positive, so their children are the values 1..hi plus a "zero" child, which is
a node, or -1 when the rank check closes it. Other nodes have children for lo..hi.

Exit status: 0 verified, 1 rejected, 2 usage error or run under python -O.
"""
import gzip
import json
import sys
import time

if not __debug__:
    sys.stderr.write("refusing to run under python -O: checks must not be disabled\n")
    sys.exit(2)


class Reject(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise Reject(msg)


def as_int(x, what):
    need(type(x) is int, f"{what}: not an integer")
    return x


def is_prime(n):
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in small:  # deterministic for n < 3.3e24
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def factorize(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def build_matrix(m, E):
    """Rows of M_{m,E} as lists of (e, value) pairs, in the documented order."""
    rows = [[(e, 1) for e in range(1, E + 1)], [(e, e) for e in range(1, E + 1)]]
    for j in range(1, m):
        by_p = {}
        for e in range(1, E + 1):
            for p, v in factorize(e + j).items():
                by_p.setdefault(p, []).append((e, v))
        for p in sorted(by_p):
            rows.append(by_p[p])
    return rows


def rank_mod(rows, ncols, P):
    """Rank modulo the prime P of an integer matrix given as dense lists."""
    mat = [[x % P for x in r] for r in rows]
    rank = 0
    for c in range(ncols):
        piv = None
        for i in range(rank, len(mat)):
            if mat[i][c]:
                piv = i
                break
        if piv is None:
            continue
        mat[rank], mat[piv] = mat[piv], mat[rank]
        prow = mat[rank]
        inv = pow(prow[c], P - 2, P)
        prow[:] = [x * inv % P for x in prow]
        for i in range(rank + 1, len(mat)):
            fac = mat[i][c]
            if fac:
                row = mat[i]
                mat[i] = [(a - fac * b) % P for a, b in zip(row, prow)]
        rank += 1
        if rank == len(mat):
            break
    return rank


class Checker:
    def __init__(self, cert):
        self.cert = cert
        m = as_int(cert["m"], "m")
        T = as_int(cert["T"], "T")
        need(m >= 2 and T >= m + 1, "need m >= 2 and T > m")
        self.m, self.T, self.E = m, T, T - m
        need(as_int(cert["E"], "E") == self.E, "E != T - m")
        self.rows = build_matrix(m, self.E)
        self.R = len(self.rows)
        self.twoT = 2 * T

    # ---- stage 1
    def replay_steps(self):
        active = set(range(1, self.E + 1))
        steps = self.cert["steps"]
        need(isinstance(steps, list), "steps is not a list")
        for t, st in enumerate(steps):
            need(isinstance(st, list) and len(st) == 3, f"step {t}: bad shape")
            q, L, y = st
            as_int(q, f"step {t} q")
            as_int(L, f"step {t} L")
            need(q in active, f"step {t}: column {q} is not active")
            need(L > 0, f"step {t}: L <= 0")
            w = {}
            for pair in y:
                need(isinstance(pair, list) and len(pair) == 2, f"step {t}: bad y entry")
                i, c = as_int(pair[0], f"step {t} row"), as_int(pair[1], f"step {t} coef")
                need(0 <= i < self.R, f"step {t}: row index out of range")
                for e, v in self.rows[i]:
                    if e in active:
                        w[e] = w.get(e, 0) + c * v
            w[q] = w.get(q, 0) + L
            for e in active:
                need(self.twoT * abs(w.get(e, 0)) < L * e,
                     f"step {t} (q={q}): inequality fails at column {e}")
            active.discard(q)
        return active

    # ---- stage 2
    def final_stage(self, active):
        fin = self.cert["final"]
        kind = fin["kind"]
        if kind == "empty":
            need(not active, f"final kind 'empty' but {len(active)} columns are still active")
            return "all coordinates eliminated by dual steps"
        A = sorted(active)
        n = len(A)
        pos = {e: j for j, e in enumerate(A)}
        P = as_int(fin["prime"], "prime")
        need(P > 2 and P < (1 << 64) and is_prime(P), "prime is not a prime below 2^64")
        self.n, self.A, self.P = n, A, P
        self.Msp, self.Mdense = [], []
        for row in self.rows:
            sp = [(pos[e], v) for e, v in row if e in pos]
            if sp:
                self.Msp.append(sp)
                dense = [0] * n
                for j, v in sp:
                    dense[j] = v
                self.Mdense.append(dense)
        if kind == "fullrank":
            need(rank_mod(self.Mdense, n, P) == n, "rank of M on active columns is below n mod P")
            return f"{n} active columns, full column rank mod {P}"
        need(kind == "tree", f"unknown final kind {kind!r}")
        C = fin["C"]
        need(isinstance(C, list) and C, "C missing")
        self.d = len(C)
        for r in C:
            need(isinstance(r, list) and len(r) == n, "C row has wrong length")
            for x in r:
                as_int(x, "C entry")
        self.C = C
        self.Csp = [[(j, v) for j, v in enumerate(r) if v] for r in C]
        self.nodes = fin["nodes"]
        need(isinstance(self.nodes, list) and self.nodes, "nodes missing")
        self.seen = set()
        self.n_nodes = 0
        self.n_proofs = 0
        self.n_terminal = 0
        sys.setrecursionlimit(max(10000, 4 * self.d + 1000))
        self.visit(0, [], True)
        need(len(self.seen) == len(self.nodes), "certificate has unreachable nodes")
        return (f"{n} active columns, tree with {self.n_nodes} nodes, "
                f"{self.n_proofs} bound proofs, {self.n_terminal} rank-closed chain end(s)")

    def check_bound(self, proof, k, sig, c, F):
        """Exactly check the proof of  sig * z_k <= c  on the node with fixed values F."""
        need(isinstance(proof, list) and len(proof) == 3, "bad proof shape")
        D, mu, y = proof
        as_int(D, "D")
        need(D > 0, "D <= 0")
        need(isinstance(mu, list) and len(mu) == len(F), "mu length != number of fixed values")
        need(isinstance(y, list) and len(y) == len(self.Msp), "y length != number of rows of M_A")
        f = [0] * self.n
        Dsig = D * sig
        for j, v in self.Csp[k]:
            f[j] += Dsig * v
        beta = D * (c + 1)
        for (i, a), mj in zip(F, mu):
            as_int(mj, "mu")
            if mj:
                for j, v in self.Csp[i]:
                    f[j] -= mj * v
                beta -= mj * a
        for r, yr in enumerate(y):
            as_int(yr, "y")
            if yr:
                for j, v in self.Msp[r]:
                    f[j] += yr * v
        need(beta > 0, "beta <= 0")
        twoT, A = self.twoT, self.A
        for j in range(self.n):
            need(twoT * abs(f[j]) < beta * A[j], f"bound inequality fails at column {A[j]}")
        self.n_proofs += 1

    def visit(self, nid, F, chain):
        as_int(nid, "node id")
        need(0 <= nid < len(self.nodes), "node id out of range")
        need(nid not in self.seen, f"node {nid} reached twice")
        self.seen.add(nid)
        self.n_nodes += 1
        node = self.nodes[nid]
        k = as_int(node["k"], "k")
        need(0 <= k < self.d, "k out of range")
        need(all(k != i for i, _ in F), "coordinate fixed twice on a path")
        hi = as_int(node["hi"], "hi")
        self.check_bound(node["up"], k, 1, hi, F)
        kids = node["kids"]
        need(isinstance(kids, list), "kids is not a list")
        if chain:
            need("lo" not in node and "dn" not in node, "chain node with a lower bound")
            values = list(range(1, hi + 1))
        else:
            need("zero" not in node, "non-chain node with a zero child")
            lo = as_int(node["lo"], "lo")
            self.check_bound(node["dn"], k, -1, -lo, F)
            values = list(range(lo, hi + 1))
        need(len(kids) == len(values), f"node {nid}: {len(kids)} children for {len(values)} values")
        left = self.d - len(F) - 1
        need(left > 0 or not values, f"node {nid}: values left at full depth")
        for val, kid in zip(values, kids):
            self.visit(kid, F + [(k, val)], False)
        if chain:
            zero = as_int(node["zero"], "zero")
            F0 = F + [(k, 0)]
            if zero == -1:
                rows = self.Mdense + [self.C[i] for i, _ in F0]
                need(rank_mod(rows, self.n, self.P) == self.n,
                     f"node {nid}: zero chain end is not closed by the rank check")
                self.n_terminal += 1
            else:
                self.visit(zero, F0, True)


def load(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        return json.load(fh)


def main():
    args = sys.argv[1:]
    expect = {}
    path = None
    while args:
        a = args.pop(0)
        if a in ("-m", "-T") and args:
            expect[a] = int(args.pop(0))
        elif path is None:
            path = a
        else:
            path = None
            break
    if path is None or "-m" not in expect or "-T" not in expect:
        sys.stderr.write("usage: verify_collision_cert.py -m M -T T certificate.json[.gz]\n")
        return 2
    t0 = time.time()
    try:
        cert = load(path)
        ck = Checker(cert)
        need(ck.m == expect["-m"], f"certificate has m={ck.m}, expected {expect['-m']}")
        need(ck.T == expect["-T"], f"certificate has T={ck.T}, expected {expect['-T']}")
        print(f"m={ck.m} T={ck.T} E={ck.E}: matrix has {ck.R} rows (rebuilt here)")
        active = ck.replay_steps()
        print(f"  {len(cert['steps'])} dual steps replayed, {len(active)} columns left active")
        what = ck.final_stage(active)
        print(f"  final stage: {what}")
    except Reject as ex:
        print(f"REJECTED: {ex}")
        return 1
    except (KeyError, TypeError, ValueError, IndexError, json.JSONDecodeError, OSError) as ex:
        print(f"REJECTED: malformed certificate ({type(ex).__name__}: {ex})")
        return 1
    except Exception as ex:  # anything unexpected is a rejection, never a pass
        print(f"REJECTED: unexpected error ({type(ex).__name__}: {ex})")
        return 1
    print(f"VERIFIED: no nonzero integer h with M_(m={ck.m},E={ck.E}) h = 0 and "
          f"(1/2) sum e|h_e| <= {ck.T}; so no depth-{ck.m} collision of weight <= {ck.T} "
          f"({time.time() - t0:.1f}s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
