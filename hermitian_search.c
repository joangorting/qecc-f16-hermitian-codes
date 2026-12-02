#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

/*
 * Exact Hermitian Self-Orthogonal Linear Quantum Code Search (F_9 for q=3, F_16 for q=4)
 * with Exact 1-Row Isotropic-Swap Tabu / Simulated Annealing + Exhaustive MITM Distance Certifier.
 *
 * Math:
 *   An [n, mc]_{q^2} linear code C with generator matrix G (mc x n) satisfying G * G^dagger = 0
 *   (Hermitian inner product <u, v>_H = sum_j u_j * v_j^q = 0) yields an exact stabilizer
 *   quantum code [[n, k, d]]_q with k = n - 2*mc and distance
 *     d = min { wt(v) : v in C^{perp_H} \ C }  (pure if min wt(C^{perp_H} \ {0}) >= d).
 *
 * Supports:
 *   - q = 3: F_9 = F_3[w] / (w^2 + 1), elements 0..8 as a + 3*b (a,b in {0,1,2}), conj(a+bw) = a-bw.
 *   - q = 4: F_16 = F_2[a] / (a^4 + a + 1), elements 0..15, conj(x) = x^4.
 *
 * Exhaustive distance check (MITM) supports exact d_target in {4, 5, 6, 7}:
 *   - d_target = 4: checks all wt <= 3 (split wt<=2 vs wt<=1)
 *   - d_target = 5: checks all wt <= 4 (split wt<=2 vs wt<=2)
 *   - d_target = 6: checks all wt <= 5 (split wt<=3 vs wt<=2, for small n <= 22)
 *   - d_target = 7: checks all wt <= 6 (direct dual enumeration when dual_dim <= 8, e.g. [[14,0,7]]_3!)
 *
 * Zero dependencies, portable C11 (macOS Apple Silicon + Linux).
 */

#define MAX_N 64
#define MAX_MC 16

/* Runtime finite field tables for F_{q^2} (Q2 = 9 or 16) */
static int Q_BASE = 4;
static int Q2 = 16;
static uint8_t F_ADD[16][16];
static uint8_t F_SUB[16][16];
static uint8_t F_MUL[16][16];
static uint8_t F_INV[16];
static uint8_t F_CONJ[16];
static uint8_t F_NEG[16];

static void init_field(int q) {
    Q_BASE = q;
    Q2 = q * q;
    memset(F_ADD, 0, sizeof(F_ADD));
    memset(F_SUB, 0, sizeof(F_SUB));
    memset(F_MUL, 0, sizeof(F_MUL));
    memset(F_INV, 0, sizeof(F_INV));
    memset(F_CONJ, 0, sizeof(F_CONJ));
    memset(F_NEG, 0, sizeof(F_NEG));

    if (q == 3) {
        /* F_9 = F_3[w] / (w^2 + 1); element = a + 3*b, a,b in {0,1,2} */
        for (int x = 0; x < 9; x++) {
            int ax = x % 3, bx = x / 3;
            F_NEG[x] = (uint8_t)(((3 - ax) % 3) + 3 * ((3 - bx) % 3));
            /* Frobenius x -> x^3: w^3 = -w, so (a + bw)^3 = a - bw */
            F_CONJ[x] = (uint8_t)(ax + 3 * ((3 - bx) % 3));
            for (int y = 0; y < 9; y++) {
                int ay = y % 3, by = y / 3;
                F_ADD[x][y] = (uint8_t)(((ax + ay) % 3) + 3 * ((bx + by) % 3));
                F_SUB[x][y] = (uint8_t)(((ax - ay + 3) % 3) + 3 * ((bx - by + 3) % 3));
                /* (ax + bx w)(ay + by w) = (ax*ay - bx*by) + (ax*by + bx*ay) w */
                int ra = (ax * ay - bx * by) % 3;
                if (ra < 0) ra += 3;
                int rb = (ax * by + bx * ay) % 3;
                F_MUL[x][y] = (uint8_t)(ra + 3 * rb);
            }
        }
        for (int x = 1; x < 9; x++) {
            for (int y = 1; y < 9; y++) {
                if (F_MUL[x][y] == 1) F_INV[x] = (uint8_t)y;
            }
        }
    } else if (q == 4) {
        /* F_16 = F_2[a] / (a^4 + a + 1), bitmask 0..15 */
        for (int x = 0; x < 16; x++) {
            F_NEG[x] = (uint8_t)x;
            for (int y = 0; y < 16; y++) {
                F_ADD[x][y] = (uint8_t)(x ^ y);
                F_SUB[x][y] = (uint8_t)(x ^ y);
                int p = 0, a = x, b = y;
                for (int i = 0; i < 4; i++) {
                    if (b & 1) p ^= a;
                    int hi = a & 8;
                    a <<= 1;
                    if (hi) a ^= 0x13; /* x^4 + x + 1 */
                    b >>= 1;
                }
                F_MUL[x][y] = (uint8_t)(p & 15);
            }
        }
        for (int x = 0; x < 16; x++) {
            /* x^4 = ((x^2)^2) */
            uint8_t x2 = F_MUL[x][x];
            F_CONJ[x] = F_MUL[x2][x2];
            if (x > 0) {
                for (int y = 1; y < 16; y++) {
                    if (F_MUL[x][y] == 1) F_INV[x] = (uint8_t)y;
                }
            }
        }
    } else {
        fprintf(stderr, "Unsupported q=%d (use 3 or 4)\n", q);
        exit(1);
    }
}

static inline uint8_t herm_ip(int n, const uint8_t *u, const uint8_t *v) {
    uint8_t acc = 0;
    for (int j = 0; j < n; j++) {
        if (u[j] && v[j]) {
            acc = F_ADD[acc][F_MUL[u[j]][F_CONJ[v[j]]]];
        }
    }
    return acc;
}

/* SplitMix64 PRNG */
static uint64_t rng_state;
static inline uint64_t rng_next(void) {
    uint64_t z = (rng_state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static inline int rng_int(int bound) {
    return (int)(rng_next() % (uint64_t)bound);
}

/* Compute basis of Hermitian orthogonal complement of rows H[0..r-1] in F_{q^2}^n.
 * Returns dimension d_out = n - rank(H), basis stored in B[0..d_out-1][0..n-1].
 * Note: v in H^{perp_H} iff sum_j H[i][j] * conj(v_j) = 0 iff sum_j conj(H[i][j]) * v_j = 0!
 */
static int herm_nullspace(int n, int r, uint8_t H[][MAX_N], uint8_t B[][MAX_N]) {
    uint8_t M[MAX_MC][MAX_N];
    for (int i = 0; i < r; i++) {
        for (int j = 0; j < n; j++) M[i][j] = F_CONJ[H[i][j]];
    }
    int piv_col[MAX_MC];
    int is_piv[MAX_N];
    memset(is_piv, 0, sizeof(is_piv));
    int rank = 0;
    for (int col = 0; col < n && rank < r; col++) {
        int sel = -1;
        for (int i = rank; i < r; i++) {
            if (M[i][col] != 0) { sel = i; break; }
        }
        if (sel < 0) continue;
        if (sel != rank) {
            for (int j = 0; j < n; j++) {
                uint8_t tmp = M[rank][j]; M[rank][j] = M[sel][j]; M[sel][j] = tmp;
            }
        }
        uint8_t inv = F_INV[M[rank][col]];
        for (int j = 0; j < n; j++) M[rank][j] = F_MUL[M[rank][j]][inv];
        for (int i = 0; i < r; i++) {
            if (i == rank || M[i][col] == 0) continue;
            uint8_t fac = M[i][col];
            for (int j = 0; j < n; j++) {
                M[i][j] = F_SUB[M[i][j]][F_MUL[fac][M[rank][j]]];
            }
        }
        piv_col[rank] = col;
        is_piv[col] = 1;
        rank++;
    }
    int dim = 0;
    for (int col = 0; col < n; col++) {
        if (is_piv[col]) continue;
        memset(B[dim], 0, n);
        B[dim][col] = 1;
        for (int i = 0; i < rank; i++) {
            if (M[i][col] != 0) B[dim][piv_col[i]] = F_NEG[M[i][col]];
        }
        dim++;
    }
    return dim;
}

/* Check if v is in rowspace(G[0..r-1]) */
static int in_rowspace(int n, int r, uint8_t G[][MAX_N], const uint8_t *v) {
    uint8_t M[MAX_MC + 1][MAX_N];
    for (int i = 0; i < r; i++) memcpy(M[i], G[i], n);
    memcpy(M[r], v, n);
    int rank = 0;
    for (int col = 0; col < n && rank < r; col++) {
        int sel = -1;
        for (int i = rank; i < r; i++) if (M[i][col]) { sel = i; break; }
        if (sel < 0) continue;
        if (sel != rank) {
            for (int j = 0; j < n; j++) { uint8_t t = M[rank][j]; M[rank][j] = M[sel][j]; M[sel][j] = t; }
        }
        uint8_t inv = F_INV[M[rank][col]];
        for (int j = 0; j < n; j++) M[rank][j] = F_MUL[M[rank][j]][inv];
        for (int i = rank + 1; i <= r; i++) {
            if (M[i][col]) {
                uint8_t f = M[i][col];
                for (int j = 0; j < n; j++) M[i][j] = F_SUB[M[i][j]][F_MUL[f][M[rank][j]]];
            }
        }
        rank++;
    }
    for (int j = 0; j < n; j++) if (M[r][j] != 0) return 0;
    return 1;
}

/* Sample a random Hermitian isotropic vector v in span(B[0..dim-1]) that is NOT in span(G[0..r-1]).
 * Uses fast random sampling + 2-vector isotropic solve when needed!
 */
static int sample_isotropic_in_span(int n, int r, uint8_t G[][MAX_N], int dim, uint8_t B[][MAX_N], uint8_t *out) {
    /* First try direct random combinations: for any nondegenerate Hermitian form over F_{q^2},
     * fraction of isotropic vectors is ~ 1/q (1/3 for q=3, 1/4 for q=4) — succeeds in ~3-4 tries! */
    for (int attempt = 0; attempt < 256; attempt++) {
        memset(out, 0, n);
        int nz = 0;
        for (int i = 0; i < dim; i++) {
            uint8_t c = (uint8_t)rng_int(Q2);
            if (!c) continue;
            nz = 1;
            for (int j = 0; j < n; j++) {
                if (B[i][j]) out[j] = F_ADD[out[j]][F_MUL[c][B[i][j]]];
            }
        }
        if (!nz) continue;
        if (herm_ip(n, out, out) != 0) continue;
        if (r > 0 && in_rowspace(n, r, G, out)) continue;
        return 1;
    }
    return 0;
}

/* Generate random rank-mc Hermitian self-orthogonal matrix G (mc x n) */
static int random_hermitian_code(int n, int mc, uint8_t G[][MAX_N]) {
    uint8_t B[MAX_N][MAX_N];
    for (int r = 0; r < mc; r++) {
        int dim = herm_nullspace(n, r, G, B);
        if (dim <= r) return 0;
        if (!sample_isotropic_in_span(n, r, G, dim, B, G[r])) return 0;
    }
    return 1;
}

/* Syndrome packing: mc elements of F_{q^2} -> uint64_t (4 bits per row, supports mc <= 16). */
static inline uint64_t single_syn_herm(int mc, uint8_t G[][MAX_N], int col, uint8_t val) {
    /* Syndrome of e_col * val against G is s_i = G[i][col] * conj(val) */
    uint8_t cv = F_CONJ[val];
    uint64_t s = 0;
    for (int i = 0; i < mc; i++) {
        uint8_t v = F_MUL[G[i][col]][cv];
        s |= ((uint64_t)v) << (4 * i);
    }
    return s;
}

static inline uint64_t syn_add(int mc, uint64_t a, uint64_t b) {
    if (Q_BASE == 4) return a ^ b;
    uint64_t res = 0;
    for (int i = 0; i < mc; i++) {
        uint8_t da = (uint8_t)((a >> (4 * i)) & 15);
        uint8_t db = (uint8_t)((b >> (4 * i)) & 15);
        res |= ((uint64_t)F_ADD[da][db]) << (4 * i);
    }
    return res;
}

static inline uint64_t syn_neg(int mc, uint64_t a) {
    if (Q_BASE == 4) return a;
    uint64_t res = 0;
    for (int i = 0; i < mc; i++) {
        uint8_t da = (uint8_t)((a >> (4 * i)) & 15);
        res |= ((uint64_t)F_NEG[da]) << (4 * i);
    }
    return res;
}

typedef struct {
    uint64_t syn;
    uint8_t i1, v1;
    uint8_t i2, v2;
    uint8_t i3, v3;
} MITMEntry;

typedef struct {
    uint8_t w;
    uint8_t pos[6];
    uint8_t val[6];
} BadVec;

static int cmp_mitm(const void *a, const void *b) {
    uint64_t sa = ((const MITMEntry *)a)->syn;
    uint64_t sb = ((const MITMEntry *)b)->syn;
    return (sa > sb) - (sa < sb);
}

/* Exact exhaustive enumeration of ALL projective nonzero vectors in C^{perp_H} of weight <= max_w.
 * Supports:
 *   - max_w <= 4 (d_target <= 5): MITM wt<=2 vs wt<=2 (fast up to n=60!)
 *   - max_w == 5 (d_target == 6): MITM wt<=3 vs wt<=2 (fast up to n=22!)
 *   - direct_dual mode when dual_dim = n - mc <= 8 (exact brute force over all (Q2^dual_dim - 1)/(Q2-1) lines!
 *     For q=3, dual_dim=7 -> 597,871 lines; dual_dim=8 -> 5,380,840 lines — works for ANY max_w up to n!)
 */
static int enumerate_bad_direct_dual(int n, int mc, uint8_t G[][MAX_N], int max_w, int max_bad, BadVec *out, int check_impure) {
    uint8_t B[MAX_N][MAX_N];
    int ddim = herm_nullspace(n, mc, G, B);
    /* Enumerate all projective vectors in span(B[0..ddim-1]):
     * Leading nonzero coefficient at index lead in 0..ddim-1 is fixed to 1!
     */
    int nb = 0;
    uint8_t cur[MAX_N];
    /* Recursive DFS over coefficients c[lead+1 .. ddim-1] */
    /* Iterative stack for speed */
    uint8_t stack_vec[12][MAX_N];
    int stack_c[12];
    for (int lead = 0; lead < ddim; lead++) {
        memcpy(stack_vec[lead], B[lead], n);
        int depth = lead + 1;
        if (depth == ddim) {
            int wt = 0;
            for (int j = 0; j < n; j++) if (stack_vec[lead][j]) wt++;
            if (wt > 0 && wt <= max_w) {
                if (!check_impure || !in_rowspace(n, mc, G, stack_vec[lead])) {
                    if (nb < max_bad && out) {
                        out[nb].w = (uint8_t)wt;
                        int p = 0;
                        for (int j = 0; j < n; j++) if (stack_vec[lead][j]) { out[nb].pos[p] = (uint8_t)j; out[nb].val[p] = stack_vec[lead][j]; p++; }
                    }
                    nb++;
                }
            }
            continue;
        }
        /* Initialize coefficients for lead+1 .. ddim-1 to 0 */
        for (int i = lead + 1; i < ddim; i++) {
            stack_c[i] = 0;
            memcpy(stack_vec[i], stack_vec[i - 1], n);
        }
        while (1) {
            /* Evaluate leaf at ddim-1 */
            const uint8_t *v = stack_vec[ddim - 1];
            int wt = 0;
            for (int j = 0; j < n; j++) if (v[j]) { wt++; if (wt > max_w) break; }
            if (wt > 0 && wt <= max_w) {
                if (!check_impure || !in_rowspace(n, mc, G, v)) {
                    if (nb < max_bad && out) {
                        out[nb].w = (uint8_t)wt;
                        int p = 0;
                        for (int j = 0; j < n; j++) if (v[j]) { out[nb].pos[p] = (uint8_t)j; out[nb].val[p] = v[j]; p++; }
                    }
                    nb++;
                }
            }
            /* Increment odometer from ddim-1 down to lead+1 */
            int pos = ddim - 1;
            while (pos > lead) {
                stack_c[pos]++;
                if (stack_c[pos] < Q2) {
                    /* Update stack_vec[pos] = stack_vec[pos-1] + c * B[pos] */
                    uint8_t c = (uint8_t)stack_c[pos];
                    for (int j = 0; j < n; j++) {
                        stack_vec[pos][j] = F_ADD[stack_vec[pos - 1][j]][F_MUL[c][B[pos][j]]];
                    }
                    for (int k = pos + 1; k < ddim; k++) {
                        stack_c[k] = 0;
                        memcpy(stack_vec[k], stack_vec[k - 1], n);
                    }
                    break;
                }
                pos--;
            }
            if (pos == lead) break;
        }
    }
    (void)cur;
    return nb;
}

static int enumerate_bad_mitm(int n, int mc, uint8_t G[][MAX_N], int max_w,
                              MITMEntry *bufL, MITMEntry *bufR, int max_bad, BadVec *out, int check_impure) {
    /* Precompute single-site syndromes */
    uint64_t syn1[MAX_N][16];
    for (int j = 0; j < n; j++) {
        syn1[j][0] = 0;
        for (int v = 1; v < Q2; v++) syn1[j][v] = single_syn_herm(mc, G, j, (uint8_t)v);
    }

    int maxL = (max_w >= 5) ? 3 : 2;
    int maxR = (max_w >= 2) ? 2 : 1;

    /* Build L: weight 0 (for wt 1..maxR), plus weight maxL with first coord normalized to 1?
     * Clean canonical split for EVERY weight w in 1..max_w (projective: first nonzero entry == 1!):
     *   - w == 1: L = {0}, R = (i1, 1)
     *   - w == 2: L = {0}, R = (i1, 1; i2, v2)
     *   - w == 3: L = (i1, 1; i2, v2), R = (j1, u1) with i2 < j1
     *   - w == 4: L = (i1, 1; i2, v2), R = (j1, u1; j2, u2) with i2 < j1
     *   - w == 5: L = (i1, 1; i2, v2; i3, v3), R = (j1, u1; j2, u2) with i3 < j1
     * Look how clean that is! Every projective vector of weight 1..max_w has a UNIQUE (L, R) decomposition
     * with syn(L) + syn(R) == 0, i.e., syn(L) == neg(syn(R))!
     */
    size_t nL = 0, nR = 0;
    /* L: wt 0 */
    bufL[nL++] = (MITMEntry){0, 0xFF, 0, 0xFF, 0, 0xFF, 0};
    /* L: wt 2 (first val = 1) */
    if (max_w >= 3) {
        for (int i = 0; i < n; i++) {
            uint64_t s1 = syn1[i][1];
            for (int j = i + 1; j < n; j++) {
                for (int v2 = 1; v2 < Q2; v2++) {
                    bufL[nL++] = (MITMEntry){syn_add(mc, s1, syn1[j][v2]), (uint8_t)i, 1, (uint8_t)j, (uint8_t)v2, 0xFF, 0};
                }
            }
        }
    }
    /* L: wt 3 (first val = 1), only if max_w == 5 */
    if (max_w == 5) {
        for (int i = 0; i < n; i++) {
            uint64_t s1 = syn1[i][1];
            for (int j = i + 1; j < n; j++) {
                for (int v2 = 1; v2 < Q2; v2++) {
                    uint64_t s12 = syn_add(mc, s1, syn1[j][v2]);
                    for (int k = j + 1; k < n; k++) {
                        for (int v3 = 1; v3 < Q2; v3++) {
                            bufL[nL++] = (MITMEntry){syn_add(mc, s12, syn1[k][v3]),
                                (uint8_t)i, 1, (uint8_t)j, (uint8_t)v2, (uint8_t)k, (uint8_t)v3};
                        }
                    }
                }
            }
        }
    }

    /* R: store NEGATED syndrome so we just match L.syn == R.syn! */
    /* R: wt 1 (all v1 = 1..Q2-1; for wt1 match with L=0 we require v1==1) */
    for (int i = 0; i < n; i++) {
        for (int v1 = 1; v1 < Q2; v1++) {
            bufR[nR++] = (MITMEntry){syn_neg(mc, syn1[i][v1]), (uint8_t)i, (uint8_t)v1, 0xFF, 0, 0xFF, 0};
        }
    }
    /* R: wt 2 (all v1, v2 = 1..Q2-1) */
    if (maxR >= 2) {
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                for (int v1 = 1; v1 < Q2; v1++) {
                    uint64_t s1 = syn1[i][v1];
                    for (int v2 = 1; v2 < Q2; v2++) {
                        bufR[nR++] = (MITMEntry){syn_neg(mc, syn_add(mc, s1, syn1[j][v2])),
                            (uint8_t)i, (uint8_t)v1, (uint8_t)j, (uint8_t)v2, 0xFF, 0};
                    }
                }
            }
        }
    }

    qsort(bufL, nL, sizeof(MITMEntry), cmp_mitm);
    qsort(bufR, nR, sizeof(MITMEntry), cmp_mitm);

    int nb = 0;
    size_t a = 0, b = 0;
    while (a < nL && b < nR) {
        if (bufL[a].syn < bufR[b].syn) { a++; continue; }
        if (bufL[a].syn > bufR[b].syn) { b++; continue; }
        uint64_t syn = bufL[a].syn;
        size_t ae = a + 1; while (ae < nL && bufL[ae].syn == syn) ae++;
        size_t be = b + 1; while (be < nR && bufR[be].syn == syn) be++;
        for (size_t i = a; i < ae; i++) {
            const MITMEntry *L = &bufL[i];
            int lmax = (L->i3 != 0xFF) ? L->i3 : ((L->i2 != 0xFF) ? L->i2 : -1);
            int lw = (L->i1 == 0xFF) ? 0 : ((L->i3 != 0xFF) ? 3 : 2);
            for (size_t j = b; j < be; j++) {
                const MITMEntry *R = &bufR[j];
                int rw = (R->i2 != 0xFF) ? 2 : 1;
                int tw = lw + rw;
                if (tw > max_w) continue;
                if (lw == 0) {
                    if (R->v1 != 1) continue; /* canonical projective normalization */
                } else {
                    if (lmax >= (int)R->i1) continue;
                    /* For lw==3, only pair with rw==2 (wt 5); wt 3 and wt 4 come from lw==2! */
                    if (lw == 3 && rw != 2) continue;
                }
                BadVec bv;
                bv.w = (uint8_t)tw;
                int p = 0;
                if (lw >= 2) {
                    bv.pos[p] = L->i1; bv.val[p++] = L->v1;
                    bv.pos[p] = L->i2; bv.val[p++] = L->v2;
                    if (lw == 3) { bv.pos[p] = L->i3; bv.val[p++] = L->v3; }
                }
                bv.pos[p] = R->i1; bv.val[p++] = R->v1;
                if (rw == 2) { bv.pos[p] = R->i2; bv.val[p++] = R->v2; }
                if (check_impure) {
                    uint8_t full[MAX_N];
                    memset(full, 0, n);
                    for (int t = 0; t < bv.w; t++) full[bv.pos[t]] = bv.val[t];
                    if (in_rowspace(n, mc, G, full)) continue;
                }
                if (nb < max_bad && out) out[nb] = bv;
                nb++;
            }
        }
        a = ae; b = be;
    }
    (void)maxL;
    return nb;
}

static inline uint8_t badvec_herm_ip(const BadVec *bv, const uint8_t *v) {
    /* <bv, v>_H = sum bv.val[t] * conj(v[pos[t]]) */
    uint8_t acc = 0;
    for (int t = 0; t < bv->w; t++) {
        uint8_t vp = v[bv->pos[t]];
        if (vp) acc = F_ADD[acc][F_MUL[bv->val[t]][F_CONJ[vp]]];
    }
    return acc;
}

static int verify_herm_ortho(int n, int mc, uint8_t G[][MAX_N]) {
    int err = 0;
    for (int i = 0; i < mc; i++) {
        for (int j = i; j < mc; j++) {
            if (herm_ip(n, G[i], G[j]) != 0) err++;
        }
    }
    return err;
}

static void print_code(int q, int n, int mc, int d_target, uint8_t G[][MAX_N], int pure_bad, int impure_bad, const char *outfile) {
    int k = n - 2 * mc;
    FILE *fp = stdout;
    if (outfile && outfile[0]) {
        fp = fopen(outfile, "w");
        if (!fp) fp = stdout;
    }
    fprintf(fp, "# CERTIFIED HERMITIAN [[%d, %d, >=%d]]_%d (F_%d-linear, mc=%d, pure_wt<=%d=%d, impure_wt<=%d=%d)\n",
            n, k, d_target, q, q * q, mc, d_target - 1, pure_bad, d_target - 1, impure_bad);
    fprintf(fp, "q=%d n=%d k=%d d_min_cert=%d mc=%d\n", q, n, k, d_target, mc);
    for (int i = 0; i < mc; i++) {
        for (int j = 0; j < n; j++) fprintf(fp, "%x", G[i][j]);
        fprintf(fp, "\n");
    }
    fflush(fp);
    if (fp != stdout) fclose(fp);
}

int main(int argc, char **argv) {
    if (argc < 6) {
        fprintf(stderr, "Usage: %s <q:3|4> <n> <k> <d_target> <max_seconds> [seed] [outfile] [allow_impure:0|1]\n", argv[0]);
        return 1;
    }
    int q = atoi(argv[1]);
    int n = atoi(argv[2]);
    int k = atoi(argv[3]);
    int d_target = atoi(argv[4]);
    double max_sec = atof(argv[5]);
    uint64_t seed = (argc >= 7) ? strtoull(argv[6], NULL, 10) : (uint64_t)time(NULL);
    const char *outfile = (argc >= 8) ? argv[7] : "";
    int allow_impure = (argc >= 9) ? atoi(argv[8]) : 0;

    init_field(q);
    rng_state = seed;

    if ((n - k) % 2 != 0 || n <= 0 || n > MAX_N || k < 0 || k >= n) {
        fprintf(stderr, "Need even n-k and 0 <= k < n <= %d\n", MAX_N);
        return 1;
    }
    int mc = (n - k) / 2;
    if (mc > MAX_MC) { fprintf(stderr, "mc=%d > MAX_MC=%d\n", mc, MAX_MC); return 1; }
    int max_w = d_target - 1;
    int dual_dim = n - mc;
    int use_direct = (q == 3 && dual_dim <= 7) || (q == 4 && dual_dim <= 6);
    if (!use_direct && max_w > 5) {
        fprintf(stderr, "Unsupported max_w=%d for dual_dim=%d (use max_w<=5 or small dual_dim)\n", max_w, dual_dim);
        return 1;
    }

    MITMEntry *bufL = NULL, *bufR = NULL;
    if (!use_direct) {
        size_t capL = 1 + (size_t)n * (n - 1) / 2 * (Q2 - 1) + 16;
        if (max_w == 5) capL += (size_t)n * (n - 1) * (n - 2) / 6 * (Q2 - 1) * (Q2 - 1);
        size_t capR = (size_t)n * (Q2 - 1) + (size_t)n * (n - 1) / 2 * (Q2 - 1) * (Q2 - 1) + 16;
        bufL = malloc(capL * sizeof(MITMEntry));
        bufR = malloc(capR * sizeof(MITMEntry));
        if (!bufL || !bufR) { fprintf(stderr, "OOM allocating MITM buffers (%zu, %zu)\n", capL, capR); return 1; }
    }

    const int MAX_BAD = 200000;
    BadVec *bad = malloc(MAX_BAD * sizeof(BadVec));
    if (!bad) { fprintf(stderr, "OOM bad\n"); return 1; }

    printf("Hermitian F_%d search: [[%d, %d, >=%d]]_%d (mc=%d, dual_dim=%d, mode=%s, allow_impure=%d, max_sec=%.1f, seed=%llu)\n",
           Q2, n, k, d_target, q, mc, dual_dim, use_direct ? "DIRECT_DUAL" : "MITM", allow_impure, max_sec, (unsigned long long)seed);
    fflush(stdout);

    struct timespec t0, tnow;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    uint8_t G[MAX_MC][MAX_N], Gsub[MAX_MC][MAX_N], B[MAX_N][MAX_N], cand[MAX_N], best_cand[MAX_N];
    int global_best = 1000000000;
    long restarts = 0, total_steps = 0;

    while (1) {
        clock_gettime(CLOCK_MONOTONIC, &tnow);
        double elapsed = (tnow.tv_sec - t0.tv_sec) + 1e-9 * (tnow.tv_nsec - t0.tv_nsec);
        if (elapsed >= max_sec) break;

        if (!random_hermitian_code(n, mc, G)) continue;
        restarts++;

        int cur_bad = use_direct
            ? enumerate_bad_direct_dual(n, mc, G, max_w, MAX_BAD, bad, allow_impure)
            : enumerate_bad_mitm(n, mc, G, max_w, bufL, bufR, MAX_BAD, bad, allow_impure);
        if (cur_bad < global_best) {
            global_best = cur_bad;
            printf("[%.1fs] restart=%ld initial best=%d\n", elapsed, restarts, global_best);
            fflush(stdout);
        }

        int stagnation = 0;
        int max_stag = 24;
        while (stagnation < max_stag) {
            if (cur_bad == 0) {
                /* FULL INDEPENDENT RE-VERIFICATION inside C */
                int ortho_err = verify_herm_ortho(n, mc, G);
                int pure_b = use_direct
                    ? enumerate_bad_direct_dual(n, mc, G, max_w, MAX_BAD, NULL, 0)
                    : enumerate_bad_mitm(n, mc, G, max_w, bufL, bufR, MAX_BAD, NULL, 0);
                int imp_b = allow_impure ? (use_direct
                    ? enumerate_bad_direct_dual(n, mc, G, max_w, MAX_BAD, NULL, 1)
                    : enumerate_bad_mitm(n, mc, G, max_w, bufL, bufR, MAX_BAD, NULL, 1)) : pure_b;
                if (ortho_err == 0 && (allow_impure ? imp_b == 0 : pure_b == 0)) {
                    printf("HIT!! [[%d, %d, >=%d]]_%d found in %.2fs (restarts=%ld, steps=%ld, pure_bad=%d, imp_bad=%d)\n",
                           n, k, d_target, q, elapsed, restarts, total_steps, pure_b, imp_b);
                    print_code(q, n, mc, d_target, G, pure_b, imp_b, outfile);
                    free(bad); free(bufL); free(bufR);
                    return 0;
                }
            }
            clock_gettime(CLOCK_MONOTONIC, &tnow);
            elapsed = (tnow.tv_sec - t0.tv_sec) + 1e-9 * (tnow.tv_nsec - t0.tv_nsec);
            if (elapsed >= max_sec) break;

            /* 1-row isotropic swap move: remove random row r_drop, enumerate bad ops of (mc-1)-row code,
             * then sample many isotropic vectors in span(B) \ span(Gsub) and pick one minimizing surviving bad ops! */
            int r_drop = rng_int(mc);
            int idx = 0;
            for (int i = 0; i < mc; i++) if (i != r_drop) memcpy(Gsub[idx++], G[i], n);

            int sub_bad = use_direct
                ? enumerate_bad_direct_dual(n, mc - 1, Gsub, max_w, MAX_BAD, bad, 0)
                : enumerate_bad_mitm(n, mc - 1, Gsub, max_w, bufL, bufR, MAX_BAD, bad, 0);
            int n_eval = (sub_bad < MAX_BAD) ? sub_bad : MAX_BAD;
            int dim = herm_nullspace(n, mc - 1, Gsub, B);

            int best_surv = 1000000000;
            int got_cand = 0;
            int n_samples = (n_eval <= 200) ? 1200 : ((n_eval <= 2000) ? 400 : 120);
            for (int s = 0; s < n_samples; s++) {
                if (!sample_isotropic_in_span(n, mc - 1, Gsub, dim, B, cand)) break;
                int surv = 0;
                for (int b = 0; b < n_eval; b++) {
                    if (badvec_herm_ip(&bad[b], cand) == 0) {
                        surv++;
                        if (surv >= best_surv) break;
                    }
                }
                if (surv < best_surv) {
                    best_surv = surv;
                    memcpy(best_cand, cand, n);
                    got_cand = 1;
                    if (best_surv == 0) break;
                }
            }
            total_steps++;
            if (!got_cand) break;

            /* Accept if improved, tied with small prob, or SA uphill escape */
            int accept = 0;
            if (best_surv < cur_bad) {
                accept = 1;
                stagnation = 0;
            } else if (best_surv == cur_bad) {
                accept = 1;
                stagnation++;
            } else {
                /* Small SA escape if close */
                double T = 0.8 + 0.05 * cur_bad;
                double prob = exp(-(double)(best_surv - cur_bad) / T);
                if (((double)(rng_next() & 0xFFFFFF) / (double)0x1000000) < prob) {
                    accept = 1;
                }
                stagnation++;
            }
            if (accept) {
                memcpy(G[r_drop], best_cand, n);
                cur_bad = best_surv;
                if (allow_impure && cur_bad > 0 && cur_bad <= 15) {
                    /* Check if all surviving bad vectors are actually inside C (degenerate code!) */
                    int imp = use_direct
                        ? enumerate_bad_direct_dual(n, mc, G, max_w, MAX_BAD, NULL, 1)
                        : enumerate_bad_mitm(n, mc, G, max_w, bufL, bufR, MAX_BAD, NULL, 1);
                    if (imp == 0) cur_bad = 0;
                }
                if (cur_bad < global_best) {
                    global_best = cur_bad;
                    printf("[%.1fs] restart=%ld step=%ld NEW BEST bad=%d\n", elapsed, restarts, total_steps, global_best);
                    fflush(stdout);
                }
            }
        }
    }

    printf("Finished: restarts=%ld steps=%ld global_best_bad=%d\n", restarts, total_steps, global_best);
    free(bad); free(bufL); free(bufR);
    return 2;
}
