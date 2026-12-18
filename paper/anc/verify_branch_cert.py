#!/usr/bin/env python3
"""Exact checker for branch-forest collision lower bounds (C(6) >= 2251, C(7) >= 5026).

Python standard library only (plus verify_collision_cert.py next to it, for the matrix builder,
the dual-step replay and the modular rank); exact integer and Fraction arithmetic throughout.
It rebuilds M_{m,E} itself by trial division and trusts nothing in the chain files except
their bytes, which the manifest pins by sha256. Stored boxes, beta values, margins, ceilings,
"closed" flags, active lists and kernel claims are never used as premises.

What a successful run proves. Let T be the budget, E = T0 - m (T0 the manifest budget) and M
the integer matrix of verify_collision_cert.py (columns e = 1..E; row 0 all ones, row 1 the
entries e, then for j = 1..m-1 every prime p dividing some e+j, increasing in p, the row
(v_p(e+j))_e). The verifier proves: there is NO nonzero integer h with M h = 0 and
(1/2) sum_e e|h_e| <= T. Hence no depth-m collision of weight <= T exists, so C(m) >= T + 1.
Nothing else is claimed; in particular the result holds at exactly this T.
Box convention: M h = 0 contains row 1, sum_e e h_e = 0, so the positive and the negative part
of h each carry weight (1/2) sum e|h_e| <= T. Hence |h_e| <= floor(T/e) for every e.

The chain is a list of pieces in the manifest, replayed in order. The state is a sorted domain
D of columns and a set Z of exponents already proved to be zero (all h below are supported on
D, M h = 0, weight <= T).
  cascade   a list of dual steps [q, L, y], replayed with Checker.replay_steps of
            verify_collision_cert.py (test 2T |w_e| < L e). Steps are either the converted
            format of that verifier or dictionaries {q, L, y}. The result is D; Z is empty.
  expect    a file whose "active" list (and optionally "matrix") must equal D (and the rebuilt
            rows). A cross-check against another file's endpoint; it carries no premise.
  tree      one anchor tree (bounded-integer-branch-tree-v1) on D.
  forest    the first "trees" trees of a checkpointed forest (checkpointed-branch-forest-v1) on D.
  compress  a kernel basis K for M on the columns D minus Z (exact linear propagation, below).
Then the remaining columns D minus Z must be empty or have M of full column rank.

Trees. Tree i has an anchor a_i and a root node. The box of its root is |h_e| <= floor(T/e)
for all e in D, h_e = 0 for every earlier anchor (Z), and h_{a_i} >= 1. A split node (e, k, left,
right) divides its box into h_e <= k and h_e >= k+1, with L_e <= k < U_e; every node is visited
exactly once. A closed leaf names y (an integer vector on the rows of M on D) and a (an integer
vector on D); r = M^T y + a, beta = max_e |r_e| / e (recomputed here; the stored beta must be
at least this, and only the recomputed value is used). For every h with M h = 0 and weight
<= T: |a.h| = |r.h| <= beta sum e|h_e| <= 2T beta. The leaf is empty if the box has
max a.h < -2T beta or min a.h > 2T beta (beta = 0 allowed). Per piece the run reports the leaf
with the smallest ceiling -(max a.h)/(2 beta) or (min a.h)/(2 beta): the budget at which that
inequality would stop holding with the boxes fixed (a margin, not a premise). An alternate leaf format
gives (y, u, l) and is read as a = u - l; its stored bound b is not used. If every tree of an
ordered list is closed, every anchor a_i is zero: otherwise take the first nonzero anchor, make
it positive by h -> -h (box, weight and M h = 0 are symmetric); then h lies in that tree's root
box, which the tree shows empty.

Compression. Z is the set proved zero, kcols the columns of K, D minus kcols must lie in Z.
Checked: M K^T = 0 exactly; K vanishes on Z exactly; with n' columns outside Z,
rank_Q(M on them) >= rank_p(M) and rank_Q(K) >= rank_p(K) for the prime p = 2^61 - 1, and
rank_p(K) + rank_p(M) >= n'. Together with the exact identity M K^T = 0 this makes the modular
ranks rigorous: rank_p(K) <= rank_Q(K) <= dim ker_Q(M) <= n' - rank_Q(M) <= n' - rank_p(M)
<= rank_p(K), so the rows of K span the rational kernel of M on the columns outside Z. Every
integer h of the state lies in that span, so h_e = 0 where the column of K is identically zero.
The new domain is the columns outside Z with a nonzero column of K, and Z is emptied.
The final full-column-rank test uses rank_Q >= rank_p alone, which needs no identity.

Manifest (JSON): {"format": "branch-chain-v1", "m", "T", "pieces": [piece, ...]}; every piece
has "role", "path" (relative to this script's directory, or absolute) and "sha256"; forests
add "trees" (the number of leading trees used: later trees may be open and are ignored) and
"input" ({"path", "sha256"}: the forest's input_sha256 must equal it and its active list and
matrix must equal D and the rebuilt rows); compress adds "columns_key" and "rows_key"; expect
adds "active_key" and optionally "matrix_key".

Usage: python3 -I -B verify_branch_cert.py [--T N] certificates/c6_T2250_branch.json
  --T N   check the same chain at a budget N <= T instead (columns stay 1..E of the manifest);
          N above the manifest budget is refused, since the chain does not cover columns past E.
Exit status: 0 PASS, 1 FAIL, 2 usage error or run under python -O. The last line is PASS or FAIL.
"""
import gzip
import hashlib
import json
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)  # python -I drops the script directory
from verify_collision_cert import Checker, Reject, need, rank_mod  # noqa: E402

P_RANK = (1 << 61) - 1  # prime modulus of the rank checks (a Mersenne prime)


def read_pinned(piece):
    """Read the file named by a manifest piece, check its sha256, return the parsed JSON."""
    need(isinstance(piece.get("path"), str) and isinstance(piece.get("sha256"), str),
         "piece without path or sha256")
    full = os.path.join(HERE, piece["path"])
    with open(full, "rb") as fh:
        raw = fh.read()
    need(hashlib.sha256(raw).hexdigest() == piece["sha256"],
         f"{piece['path']}: sha256 differs from the manifest")
    if piece["path"].endswith(".gz"):
        raw = gzip.decompress(raw)
    return json.loads(raw)


class Domain:
    """Columns D (sorted) and the rows of M on them: sparse (column index, value) lists in the
    order of build_matrix, rows with no entry in D dropped."""

    def __init__(self, full_rows, D):
        self.D = D
        self.n = len(D)
        self.pos = {e: j for j, e in enumerate(D)}
        self.rows = []
        for row in full_rows:
            sp = [(self.pos[e], v) for e, v in row if e in self.pos]
            if sp:
                self.rows.append(sp)

    def dense(self):
        out = []
        for sp in self.rows:
            r = [0] * self.n
            for j, v in sp:
                r[j] = v
            out.append(r)
        return out


def leaf_data(dom, y, a, what):
    """r = M^T y + a on the domain; returns a as sparse (column, coef) and beta = bn/bd with
    beta = max_e |r_e| / e. Repeated entries add (any integer y, a is a valid multiplier)."""
    r = [0] * dom.n
    for pair in y:
        need(type(pair) is list and len(pair) == 2 and type(pair[0]) is int
             and type(pair[1]) is int, f"{what}: bad y entry")
        i, c = pair
        need(0 <= i < len(dom.rows), f"{what}: row index out of range")
        if c:
            for j, v in dom.rows[i]:
                r[j] += c * v
    acc = {}
    for pair in a:
        need(type(pair) is list and len(pair) == 2 and type(pair[0]) is int
             and type(pair[1]) is int, f"{what}: bad a entry")
        need(pair[0] in dom.pos, f"{what}: a names a column outside the domain")
        j = dom.pos[pair[0]]
        acc[j] = acc.get(j, 0) + pair[1]
    for j, c in acc.items():
        r[j] += c
    bn, bd = 0, 1
    for j, x in enumerate(r):
        x = abs(x)
        if x * bd > bn * dom.D[j]:
            bn, bd = x, dom.D[j]
    return [(j, c) for j, c in acc.items() if c], bn, bd


def stored_beta_ok(st, what, bn, bd, sbn, sbd):
    need(type(sbn) is int and type(sbd) is int and sbd > 0 and sbn >= 0, f"{what}: bad stored beta")
    need(sbn * bd >= bn * sbd, f"{what}: stored beta is below max |r_e|/e")
    if sbn * bd > bn * sbd:
        st["beta_above"] += 1


def new_stats():
    return {"trees": 0, "nodes": 0, "splits": 0, "closed": 0, "beta0": 0, "beta_above": 0,
            "depth": 0, "ceil": None, "ceil_at": None}


def check_trees(dom, T, nodes, trees, zeros, leaf_cert, st):
    """Check the ordered trees [(anchor, root), ...] on dom; zeros (exponents) grows by the
    anchors. leaf_cert(certificate field of a node) -> (a sparse, beta numerator, denominator)."""
    n, D, pos = dom.n, dom.D, dom.pos
    twoT = 2 * T
    hi = [T // e for e in D]
    need(all(h >= 1 for h in hi), "some floor(T/e) is below 1")
    seen = set()
    for ti, (anchor, root) in enumerate(trees):
        need(type(anchor) is int and anchor in pos, f"tree {ti}: anchor is not an active column")
        need(anchor not in zeros, f"tree {ti}: anchor {anchor} already proved zero")
        L = [-h for h in hi]
        U = hi[:]
        for z in zeros:
            L[pos[z]] = U[pos[z]] = 0
        L[pos[anchor]] = 1
        work = [("e", root, None, 0)]
        while work:
            it = work.pop()
            if it[0] == "u":  # undo marker: restore the box after both children
                L[it[1]], U[it[1]] = it[2], it[3]
                continue
            _, nid, mod, depth = it
            if mod is not None:
                c, right, k = mod
                work.append(("u", c, L[c], U[c]))
                if right:
                    L[c] = k + 1
                else:
                    U[c] = k
            need(type(nid) is int and 0 <= nid < len(nodes), f"tree {ti}: node id out of range")
            need(nid not in seen, f"node {nid} reached twice")
            seen.add(nid)
            nd = nodes[nid]
            need(nd["id"] == nid, f"node {nid}: id field differs from its position")
            st["nodes"] += 1
            st["depth"] = max(st["depth"], depth)
            status = nd["status"]
            if status == "split":
                sp = nd["split"]
                e, k, lid, rid = sp["e"], sp["threshold"], sp["left"], sp["right"]
                need(type(e) is int and type(k) is int and e in pos, f"node {nid}: bad split")
                c = pos[e]
                need(L[c] <= k < U[c], f"node {nid}: threshold {k} outside [{L[c]},{U[c]})")
                need(type(lid) is int and type(rid) is int and lid != rid,
                     f"node {nid}: bad child ids")
                st["splits"] += 1
                work.append(("e", rid, (c, True, k), depth + 1))
                work.append(("e", lid, (c, False, k), depth + 1))
            elif status == "closed":
                a, bn, bd = leaf_cert(nd["certificate"])
                smax = smin = 0
                for j, v in a:
                    if v > 0:
                        smax += v * U[j]
                        smin += v * L[j]
                    else:
                        smax += v * L[j]
                        smin += v * U[j]
                # empty iff max a.h < -2T beta or min a.h > 2T beta, beta = bn/bd
                up = smax * bd < -twoT * bn
                dn = smin * bd > twoT * bn
                need(up or dn, f"node {nid} (tree {ti}, anchor {anchor}): leaf box is not empty "
                     f"by its inequality")
                st["closed"] += 1
                if bn == 0:
                    st["beta0"] += 1
                else:
                    # ceiling cn/cd: with the boxes held fixed the leaf inequality fails once the
                    # budget reaches it; the smallest ceiling over all leaves is reported
                    cn = max(-smax * bd if up else -1, smin * bd if dn else -1)
                    cd = 2 * bn
                    if st["ceil"] is None or cn * st["ceil"][1] < st["ceil"][0] * cd:
                        st["ceil"] = (cn, cd)
                        st["ceil_at"] = (nid, ti, anchor)
            else:
                need(False, f"node {nid} (tree {ti}, anchor {anchor}): status {status!r}")
        zeros.add(anchor)
        st["trees"] += 1


def describe(st):
    s = (f"{st['trees']} trees, {st['nodes']} nodes, {st['splits']} splits, {st['closed']} closed "
         f"leaves ({st['beta0']} with beta = 0), max depth {st['depth']}, "
         f"{st['beta_above']} certificates with stored beta above the recomputed one")
    if st["ceil"] is not None:
        c = Fraction(*st["ceil"])
        s += (f"; tightest leaf ceiling {c} = {float(c):.7f} "
              f"(node {st['ceil_at'][0]}, tree {st['ceil_at'][1]}, anchor {st['ceil_at'][2]})")
    return s


def cascade_steps(c):
    """Steps in the format of verify_collision_cert.py from either accepted file format."""
    out = []
    for s in c["steps"]:
        if isinstance(s, dict):
            out.append([s["q"], s["L"], [[i, y] for i, y in s["y"]]])
        else:
            out.append(s)
    return out


def compress(dom, Z, full_rows, K):
    """Exact linear propagation of the module docstring; returns the new sorted domain."""
    kcols, rows = K["cols"], K["rows"]
    need(isinstance(kcols, list) and all(type(e) is int for e in kcols)
         and kcols == sorted(set(kcols)) and set(kcols) <= set(dom.D),
         "kernel columns are not a sorted subset of the domain")
    need(set(dom.D) - set(kcols) <= Z, "a domain column outside the kernel columns is not proved zero")
    n = len(kcols)
    need(isinstance(rows, list) and rows and all(
        isinstance(r, list) and len(r) == n and all(type(x) is int for x in r) for r in rows),
        "kernel rows have the wrong shape")
    kd = Domain(full_rows, kcols)
    for r in rows:
        for sp in kd.rows:
            need(sum(v * r[j] for j, v in sp) == 0, "kernel row does not satisfy M K^T = 0")
    free = [j for j, e in enumerate(kcols) if e not in Z]
    for j, e in enumerate(kcols):
        if e in Z:
            need(all(r[j] == 0 for r in rows), f"kernel does not vanish on the proved zero {e}")
    sub = Domain(full_rows, [kcols[j] for j in free])
    rA = rank_mod(sub.dense(), len(free), P_RANK)
    rK = rank_mod([[r[j] for j in free] for r in rows], len(free), P_RANK)
    need(rK + rA >= len(free),
         f"rank test fails: rank(K) {rK} + rank(M) {rA} < {len(free)} columns outside Z")
    newD = [kcols[j] for j in free if any(r[j] for r in rows)]
    return newD, len(free), rA, rK


def verify(manifest, T_override):
    t0 = time.time()
    need(manifest.get("format") == "branch-chain-v1", "unknown manifest format")
    m, T0 = manifest["m"], manifest["T"]
    need(type(m) is int and type(T0) is int and m >= 2 and T0 > m, "bad m or T")
    T = T0 if T_override is None else T_override
    # The chain covers columns 1..T0-m only; a claim for a larger budget needs columns up to T-m.
    need(T <= T0, "--T above the manifest budget needs a chain built for E = T - m")
    pieces = manifest["pieces"]
    need(isinstance(pieces, list) and pieces and pieces[0].get("role") == "cascade",
         "the first piece must be the cascade")
    print(f"m={m} T={T} (manifest T={T0}) E={T0 - m}: {len(pieces)} pieces")
    full_rows = None
    D = None
    dom = None
    Z = set()
    tot = {"trees": 0, "nodes": 0, "splits": 0, "closed": 0}

    def add_totals(st):
        for k in tot:
            tot[k] += st[k]

    for idx, piece in enumerate(pieces):
        role = piece["role"]
        data = read_pinned(piece)
        tag = f"[{idx}] {role} {os.path.basename(piece['path'])}"
        if role == "cascade":
            need(idx == 0, "cascade must be the first piece")
            need((data["m"], data["T"], data["E"]) == (m, T0, T0 - m),
                 "cascade header differs from the manifest")
            steps = cascade_steps(data)
            ck = Checker({"m": m, "T": T0, "E": T0 - m, "steps": steps})
            ck.T, ck.twoT = T, 2 * T  # budget override for negative controls
            D = sorted(ck.replay_steps())
            full_rows = ck.rows
            dom = Domain(full_rows, D)
            print(f"{tag}: {len(steps)} dual steps replayed, {len(D)} columns left, "
                  f"{len(full_rows)} rows of M rebuilt, {len(dom.rows)} on the domain "
                  f"({time.time() - t0:.0f}s)")
        elif role == "expect":
            need(data[piece["active_key"]] == D, f"{tag}: active list differs from the domain")
            if "matrix_key" in piece:
                need(data[piece["matrix_key"]] == dom.dense(), f"{tag}: matrix differs from the rebuild")
            print(f"{tag}: active list{' and matrix' if 'matrix_key' in piece else ''} equal the "
                  f"{len(D)}-column domain")
        elif role in ("tree", "forest"):
            need((data["m"], data["T"], data["E"]) == (m, T0, T0 - m), f"{tag}: header differs")
            need(data["active"] == D, f"{tag}: active list differs from the domain")
            st = new_stats()
            if role == "tree":
                nodes = data["nodes"]
                trees = [(data["scope"]["anchor"], 0)]

                def leaf_cert(c, st=st):
                    a = [[e, v] for e, v in c["u"]] + [[e, -v] for e, v in c["l"]]
                    a_sp, bn, bd = leaf_data(dom, c["y"], a, "inline leaf")
                    stored_beta_ok(st, "inline leaf", bn, bd, c["beta_num"], c["beta_den"])
                    return a_sp, bn, bd
            else:
                inp = piece["input"]
                inp_data = read_pinned(inp)
                need(data["input_sha256"] == inp["sha256"], f"{tag}: input_sha256 differs from the input")
                need(inp_data["active"] == D and inp_data["matrix"] == dom.dense(),
                     f"{tag}: input active list or matrix differs from the rebuild")
                k = piece["trees"]
                need(type(k) is int and 0 < k <= len(data["trees"]), f"{tag}: bad tree count")
                nodes = data["nodes"]
                trees = [(t["anchor"], t["root"]) for t in data["trees"][:k]]
                pool, cache = data["certificate_pool"], {}

                def leaf_cert(i, st=st, pool=pool, cache=cache):
                    need(type(i) is int and 0 <= i < len(pool), "bad pool index")
                    if i not in cache:
                        p = pool[i]
                        a_sp, bn, bd = leaf_data(dom, p["y"], p["a"], f"pool entry {i}")
                        stored_beta_ok(st, f"pool entry {i}", bn, bd, p["beta_num"], p["beta_den"])
                        cache[i] = (a_sp, bn, bd)
                    return cache[i]
            check_trees(dom, T, nodes, trees, Z, leaf_cert, st)
            add_totals(st)
            print(f"{tag}: {describe(st)} ({time.time() - t0:.0f}s)")
        elif role == "compress":
            K = {"cols": data[piece["columns_key"]], "rows": data[piece["rows_key"]]}
            newD, nfree, rA, rK = compress(dom, Z, full_rows, K)
            print(f"{tag}: kernel basis of {len(K['rows'])} rows on {len(K['cols'])} columns, "
                  f"{len(Z)} proved zeros, M K^T = 0 exactly; mod-p ranks of M {rA} and K {rK} "
                  f"on {nfree} columns outside Z; domain {len(D)} -> {len(newD)} columns "
                  f"({time.time() - t0:.0f}s)")
            D, Z = newD, set()
            dom = Domain(full_rows, D)
        else:
            need(False, f"unknown role {role!r}")
    rest = [e for e in D if e not in Z]
    if rest:
        rd = Domain(full_rows, rest)
        r = rank_mod(rd.dense(), len(rest), P_RANK)
        need(r == len(rest), f"remaining {len(rest)} columns: rank mod p is only {r}")
        print(f"final: {len(rest)} columns left after the zeros, M full column rank {r} "
              f"mod 2^61-1, so over Q ({time.time() - t0:.0f}s)")
    else:
        print(f"final: every one of the {len(D)} domain columns is proved zero")
    print(f"chain totals: {tot['trees']} anchors proved zero by trees, {tot['nodes']} nodes, "
          f"{tot['splits']} splits, {tot['closed']} closed leaves")
    return m, T, time.time() - t0


def main():
    args = sys.argv[1:]
    T_override = None
    path = None
    while args:
        a = args.pop(0)
        if a == "--T" and args:
            T_override = int(args.pop(0))
        elif path is None:
            path = a
        else:
            path = None
            break
    if path is None:
        sys.stderr.write("usage: verify_branch_cert.py [--T N] manifest.json\n")
        return 2
    try:
        with open(path) as fh:
            manifest = json.load(fh)
        m, T, secs = verify(manifest, T_override)
    except Reject as ex:
        print(f"FAIL: {ex}")
        return 1
    except Exception as ex:  # anything unexpected is a rejection, never a pass
        print(f"FAIL: unexpected error ({type(ex).__name__}: {ex})")
        return 1
    print(f"PASS: no nonzero integer h with M h = 0 and (1/2) sum e|h_e| <= {T}; so no depth-{m} "
          f"collision of weight <= {T}, C({m}) >= {T + 1} ({secs:.0f}s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
