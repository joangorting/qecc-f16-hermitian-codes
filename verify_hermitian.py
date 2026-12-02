#!/usr/bin/env python3
"""
Independent Clean-Room Python Verifier for Hermitian Self-Orthogonal Quantum Codes
over F_9 (q=3) and F_16 (q=4).

Zero shared code with hermitian_search.c:
  1. Re-implements F_9 and F_16 arithmetic from scratch.
  2. Independently verifies exact rank = mc and exact G * G^dagger = 0.
  3. Independently computes exact minimum distance of C^{perp_H} (and C^{perp_H} \\ C)
     up to target d via exhaustive weight-by-weight or dual-space check.
  4. Includes built-in negative control (--selftest) proving corrupted codes fail.
"""
import sys, itertools, re, hashlib

def make_f9():
    # F_9 = F_3[w] / (w^2 + 1), element = a + 3*b
    add = [[0]*9 for _ in range(9)]
    mul = [[0]*9 for _ in range(9)]
    conj = [0]*9
    inv = [0]*9
    for x in range(9):
        ax, bx = x % 3, x // 3
        conj[x] = ax + 3 * ((-bx) % 3)
        for y in range(9):
            ay, by = y % 3, y // 3
            add[x][y] = (ax + ay) % 3 + 3 * ((bx + by) % 3)
            mul[x][y] = (ax*ay - bx*by) % 3 + 3 * ((ax*by + bx*ay) % 3)
    for x in range(1, 9):
        for y in range(1, 9):
            if mul[x][y] == 1:
                inv[x] = y
    return 9, add, mul, conj, inv

def make_f16():
    # F_16 = F_2[a] / (a^4 + a + 1)
    add = [[x ^ y for y in range(16)] for x in range(16)]
    mul = [[0]*16 for _ in range(16)]
    for x in range(16):
        for y in range(16):
            p, a, b = 0, x, y
            for _ in range(4):
                if b & 1: p ^= a
                hi = a & 8
                a <<= 1
                if hi: a ^= 0x13
                b >>= 1
            mul[x][y] = p & 15
    conj = [mul[mul[x][x]][mul[x][x]] for x in range(16)]
    inv = [0]*16
    for x in range(1, 16):
        for y in range(1, 16):
            if mul[x][y] == 1:
                inv[x] = y
    return 16, add, mul, conj, inv

def get_field(q):
    if q == 3: return make_f9()
    if q == 4: return make_f16()
    raise ValueError(f"Unsupported q={q}")

def rank_and_rref(mat, q):
    q2, add, mul, conj, inv = get_field(q)
    M = [row[:] for row in mat]
    r = len(M)
    n = len(M[0])
    neg = [0]*q2
    for x in range(q2):
        for y in range(q2):
            if add[x][y] == 0: neg[x] = y
    rank = 0
    pivs = []
    for col in range(n):
        if rank >= r: break
        sel = next((i for i in range(rank, r) if M[i][col] != 0), None)
        if sel is None: continue
        M[rank], M[sel] = M[sel], M[rank]
        iv = inv[M[rank][col]]
        M[rank] = [mul[v][iv] for v in M[rank]]
        for i in range(r):
            if i != rank and M[i][col] != 0:
                f = M[i][col]
                M[i] = [add[M[i][j]][neg[mul[f][M[rank][j]]]] for j in range(n)]
        pivs.append(col)
        rank += 1
    return rank, M[:rank], pivs

def verify_code(q, G, d_target, allow_impure=False):
    q2, add, mul, conj, inv = get_field(q)
    mc = len(G)
    n = len(G[0])
    k = n - 2 * mc
    if k == 0 and allow_impure:
        # For self-dual k=0 quantum codes (C = C^{perp_H}), C^{perp_H} \ C is empty;
        # distance is strictly pure minimum weight of C.
        allow_impure = False
    # 1. Rank check
    rk, rref_G, pivs_G = rank_and_rref(G, q)
    if rk != mc:
        return False, f"Rank mismatch: got {rk}, expected {mc}"
    # 2. Exact Hermitian self-orthogonality
    for i in range(mc):
        for j in range(i, mc):
            acc = 0
            for c in range(n):
                acc = add[acc][mul[G[i][c]][conj[G[j][c]]]]
            if acc != 0:
                return False, f"Hermitian inner product nonzero at rows ({i},{j}): {acc}"
    # 3. Build dual basis (nullspace of conj(G))
    Gc = [[conj[v] for v in row] for row in G]
    rk2, M, pivs = rank_and_rref(Gc, q)
    assert rk2 == mc
    neg = [0]*q2
    for x in range(q2):
        for y in range(q2):
            if add[x][y] == 0: neg[x] = y
    piv_set = set(pivs)
    dual_basis = []
    for col in range(n):
        if col in piv_set: continue
        vec = [0]*n
        vec[col] = 1
        for i, pc in enumerate(pivs):
            if M[i][col]:
                vec[pc] = neg[M[i][col]]
        dual_basis.append(vec)
    ddim = len(dual_basis)
    assert ddim == n - mc

    # Helper to check membership in C
    def in_C(v):
        w = v[:]
        for i, pc in enumerate(pivs_G):
            if w[pc] != 0:
                f = w[pc]
                w = [add[w[j]][neg[mul[f][rref_G[i][j]]]] for j in range(n)]
        return all(x == 0 for x in w)

    # 4. Exact minimum distance check up to d_target - 1
    # Choose fastest exact method:
    # Method A: direct dual enumeration if q2^ddim / (q2-1) <= 1_000_000
    # Method B: MITM syndrome check for weight <= d_target - 1 (exact!)
    dual_lines = (q2**ddim - 1) // (q2 - 1)
    if dual_lines <= 800000:
        min_pure = n + 1
        min_imp = n + 1
        for lead in range(ddim):
            rest = ddim - 1 - lead
            for coeffs in itertools.product(range(q2), repeat=rest):
                vec = dual_basis[lead][:]
                for off, c in enumerate(coeffs):
                    if c:
                        b = dual_basis[lead + 1 + off]
                        for j in range(n):
                            if b[j]:
                                vec[j] = add[vec[j]][mul[c][b[j]]]
                wt = sum(1 for x in vec if x)
                if wt < min_pure:
                    min_pure = wt
                if wt < min_imp:
                    if not in_C(vec):
                        min_imp = wt
        d_actual = min_imp if allow_impure else min_pure
        ok = (d_actual >= d_target)
        return ok, f"EXACT_DUAL verified [[{n},{k},{d_actual}]]_{q} (pure_d={min_pure}, imp_d={min_imp}, lines={dual_lines})"
    else:
        # Exact MITM over syndromes up to max_w = d_target - 1 (for max_w <= 5)
        max_w = d_target - 1
        if max_w > 5:
            return False, f"Need MITM max_w<=5 or smaller dual_dim for Python clean-room (got max_w={max_w}, ddim={ddim})"
        # Syndrome of single site (col, val) as tuple of length mc
        syn1 = [[tuple(mul[G[i][col]][conj[v]] for i in range(mc)) for v in range(q2)] for col in range(n)]
        def s_add(a, b): return tuple(add[a[i]][b[i]] for i in range(mc))
        def s_neg(a): return tuple(neg[a[i]] for i in range(mc))
        # Build right table: wt 1 and wt 2
        Rmap = {}
        for i in range(n):
            for v1 in range(1, q2):
                Rmap.setdefault(s_neg(syn1[i][v1]), []).append(((i, v1),))
        if max_w >= 2:
            for i in range(n):
                for j in range(i + 1, n):
                    for v1 in range(1, q2):
                        s1 = syn1[i][v1]
                        for v2 in range(1, q2):
                            Rmap.setdefault(s_neg(s_add(s1, syn1[j][v2])), []).append(((i, v1), (j, v2)))
        # Check wt 1, 2 (L = 0)
        z = (0,)*mc
        bad_found = []
        for ops in Rmap.get(z, []):
            if ops[0][1] != 1: continue
            if len(ops) <= max_w:
                bad_found.append(ops)
        # Check wt 3, 4 (L = wt 2 with first val=1)
        if max_w >= 3:
            for i in range(n):
                s1 = syn1[i][1]
                for j in range(i + 1, n):
                    for v2 in range(1, q2):
                        s12 = s_add(s1, syn1[j][v2])
                        for rops in Rmap.get(s12, []):
                            if j < rops[0][0] and 2 + len(rops) <= max_w:
                                bad_found.append(((i, 1), (j, v2)) + rops)
        # Check wt 5 (L = wt 3 with first val=1, R = wt 2)
        if max_w >= 5:
            for i in range(n):
                s1 = syn1[i][1]
                for j in range(i + 1, n):
                    for v2 in range(1, q2):
                        s12 = s_add(s1, syn1[j][v2])
                        for k_idx in range(j + 1, n):
                            for v3 in range(1, q2):
                                s123 = s_add(s12, syn1[k_idx][v3])
                                for rops in Rmap.get(s123, []):
                                    if len(rops) == 2 and k_idx < rops[0][0]:
                                        bad_found.append(((i, 1), (j, v2), (k_idx, v3)) + rops)
        if allow_impure:
            filtered = []
            for ops in bad_found:
                vec = [0]*n
                for pos, val in ops: vec[pos] = val
                if not in_C(vec): filtered.append(ops)
            bad_found = filtered
        ok = (len(bad_found) == 0)
        return ok, f"EXACT_MITM verified [[{n},{k},>={d_target}]]_{q}: bad_wt<={max_w}={len(bad_found)}"

def parse_code_file(path):
    txt = open(path).read()
    m = re.search(r"q=(\d+)\s+n=(\d+)\s+k=(\d+)\s+d_min_cert=(\d+)\s+mc=(\d+)", txt)
    if not m: raise ValueError("Missing header line in code file")
    q, n, k, d_cert, mc = map(int, m.groups())
    rows = []
    for line in txt.splitlines():
        line = line.strip()
        if not line or line.startswith("#") or line.startswith("q="): continue
        rows.append([int(ch, 16) for ch in line])
    assert len(rows) == mc and all(len(r) == n for r in rows)
    return q, n, k, d_cert, rows

if __name__ == "__main__":
    if len(sys.argv) >= 2 and sys.argv[1] == "--selftest":
        # Known optimal [[5, 1, 3]]_3 (q=3, mc=2) and negative control
        # Actually construct a simple valid check + corrupted check via [[4, 2, 2]]_4:
        # G = [[1, 1, 1, 1]] over F_16: <1,1>_H = 1+1+1+1 = 0 in F_16! So [[4, 2, 2]]_4!
        G4 = [[1, 1, 1, 1]]
        ok1, msg1 = verify_code(4, G4, 2)
        ok2, msg2 = verify_code(4, G4, 3) # must FAIL (d=2 < 3)
        Gbad = [[1, 1, 1, 0]] # not Hermitian self-orthogonal (1+1+1=1 != 0)
        ok3, msg3 = verify_code(4, Gbad, 2) # must FAIL
        # Negative control for k=0 (self-dual): [[4,0,2]]_4 must NOT pass d>=3 even with allow_impure=True
        G_k0 = [[1, 1, 0, 0], [0, 0, 1, 1]]
        ok4, msg4 = verify_code(4, G_k0, 3, allow_impure=True) # must FAIL (pure d=2)
        print("SELFTEST positive [[4,2,2]]_4 d>=2:", ok1, msg1)
        print("SELFTEST neg-dist [[4,2,2]]_4 d>=3:", ok2, msg2)
        print("SELFTEST neg-ortho [[4,2]]_4 bad:  ", ok3, msg3)
        print("SELFTEST neg-k0-imp [[4,0,2]]_4 d>=3:", ok4, msg4)
        assert ok1 and (not ok2) and (not ok3) and (not ok4)
        print("ALL SELFTESTS PASSED.")
        sys.exit(0)
    path = sys.argv[1]
    allow_imp = ("--impure" in sys.argv)
    q, n, k, d_cert, G = parse_code_file(path)
    sha = hashlib.sha256(open(path, "rb").read()).hexdigest()
    ok, msg = verify_code(q, G, d_cert, allow_impure=allow_imp)
    print(f"FILE={path} SHA256={sha}")
    print(f"VERDICT={'PASS' if ok else 'FAIL'} | {msg}")
    sys.exit(0 if ok else 1)
