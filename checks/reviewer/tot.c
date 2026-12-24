/* Independent check of Erdos #417 quantities.
 * Usage: tot X [lo hi] [checkpoints...]
 *  - Enumerates ALL m with phi(m) <= X by DFS over prime-power factorizations
 *    (complete: phi multiplicative, each phi(p^k) >= 1, so every partial product <= X;
 *     primes needed: all p with p-1 <= X). Marks totient bitmap T and odd-preimage bitmap O.
 *  - Segmented phi sieve for m = 1..X, with "seen value" bitmap S, gives V'(x) for every x.
 *  - Walks x = 1..X: V(x) += T[x], V'(x) += [phi(x) new]; prints checkpoints; tracks min/max of
 *    V/V' over [lo,hi] with exact fraction comparisons.
 *  - Cross-check: every phi(m), m<=X, must be marked in T.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef uint64_t u64; typedef uint32_t u32;
static u64 X;
static u32 *primes; static u64 np;
static uint8_t *T, *O, *S;      /* bit i <-> value 2i (i>=1); value 1 handled separately */
static int T1 = 0, O1 = 0;
static u64 nm = 0;              /* number of m with phi(m) <= X */

#define GETB(b,i) ((b[(i)>>3]>>((i)&7))&1)
#define SETB(b,i) (b[(i)>>3] |= (uint8_t)(1u<<((i)&7)))

static inline void mark(u64 v, int odd) {
    nm++;
    if (v == 1) { T1 = 1; if (odd) O1 = 1; return; }
    if (v & 1) { fprintf(stderr, "odd totient %llu?!\n", (unsigned long long)v); exit(1); }
    u64 i = v >> 1; SETB(T, i); if (odd) SETB(O, i);
}

static void dfs(u64 j0, u64 v, int odd) {
    u64 lim = X / v;                 /* need p-1 <= lim */
    for (u64 j = j0; j < np; j++) {
        u64 p = primes[j];
        if (p - 1 > lim) break;
        int o2 = odd && (p != 2);
        u64 f = p - 1;               /* phi(p^k) */
        for (;;) {
            u64 nv = v * f;          /* <= X */
            mark(nv, o2);
            if (j + 1 < np && nv * (u64)(primes[j + 1] - 1) <= X) dfs(j + 1, nv, o2);
            if (nv > X / p) break;   /* nv*p > X */
            f *= p;
        }
    }
}

static void sieve_primes(u64 N) {    /* all primes <= N */
    u64 half = N / 2 + 1;            /* odd index i <-> 2i+1 */
    uint8_t *c = calloc(half, 1);
    for (u64 i = 1; (2 * i + 1) * (2 * i + 1) <= N; i++) if (!c[i]) {
        u64 p = 2 * i + 1;
        for (u64 k = (p * p) / 2; k < half; k += p) c[k] = 1;
    }
    u64 cnt = (N >= 2);
    for (u64 i = 1; i < half; i++) if (!c[i] && 2 * i + 1 <= N) cnt++;
    primes = malloc(cnt * sizeof(u32)); np = 0;
    if (N >= 2) primes[np++] = 2;
    for (u64 i = 1; i < half; i++) if (!c[i] && 2 * i + 1 <= N) primes[np++] = (u32)(2 * i + 1);
    free(c);
}

int main(int argc, char **argv) {
    X = strtoull(argv[1], 0, 10);
    u64 lo = 0, hi = 0; int ci = 2;
    if (argc >= 4) { lo = strtoull(argv[2], 0, 10); hi = strtoull(argv[3], 0, 10); ci = 4; }
    int ncp = argc - ci; u64 *cp = malloc((ncp + 1) * sizeof(u64));
    for (int k = 0; k < ncp; k++) cp[k] = strtoull(argv[ci + k], 0, 10);
    cp[ncp++] = X;

    sieve_primes(X + 1);
    fprintf(stderr, "primes <= X+1: %llu\n", (unsigned long long)np);
    u64 nb = X / 2 / 8 + 2;
    T = calloc(nb, 1); O = calloc(nb, 1); S = calloc(nb, 1);
    mark(1, 1);                      /* m = 1 */
    dfs(0, 1, 1);
    fprintf(stderr, "#m with phi(m)<=X: %llu\n", (unsigned long long)nm);
    { u64 c = O1; for (u64 t = 1; 2*t <= X; t++) c += GETB(O,t); fprintf(stderr, "#values with odd preimage: %llu\n", (unsigned long long)c); }
    free(primes);

    /* small primes for segmented phi */
    u64 sq = (u64)sqrtl((long double)X) + 2;
    sieve_primes(sq);
    const u64 L = 1 << 18;
    u32 *rem = malloc(L * 4), *ph = malloc(L * 4);
    u64 V = 0, Vp = 0;
    int haveExt = 0; u64 bnV = 0, bnVp = 1, bxV = 0, bxVp = 1, bnx = 0, bnx2 = 0, bxx = 0, bxx2 = 0;
    for (u64 base = 1; base <= X; base += L) {
        u64 n = (base + L - 1 <= X) ? L : X - base + 1;
        for (u64 i = 0; i < n; i++) { rem[i] = (u32)(base + i); ph[i] = 1; }
        for (u64 j = 0; j < np; j++) {
            u64 p = primes[j];
            if (p * p > base + n - 1) break;
            u64 s = ((base + p - 1) / p) * p;
            for (u64 m = s; m < base + n; m += p) {
                u64 i = m - base; u32 r = rem[i] / (u32)p; u32 q = ph[i] * (u32)(p - 1);
                while (r % p == 0) { r /= p; q *= (u32)p; }
                rem[i] = r; ph[i] = q;
            }
        }
        for (u64 i = 0; i < n; i++) {
            u64 m = base + i;
            u64 v = ph[i]; if (rem[i] > 1) v *= (rem[i] - 1);
            /* new value? */
            int isnew;
            if (v == 1) { isnew = !(m == 2); if (!T1) { fprintf(stderr, "T miss 1\n"); return 1; } }
            else {
                u64 k = v >> 1;
                if ((v & 1) || !GETB(T, k)) { fprintf(stderr, "T miss %llu (m=%llu)\n", (unsigned long long)v, (unsigned long long)m); return 1; }
                isnew = !GETB(S, k); SETB(S, k);
            }
            Vp += isnew;
            if (m == 1) V += T1; else if (!(m & 1)) V += GETB(T, m >> 1);
            if (lo && m >= lo && m <= hi) {
                if (!haveExt) { haveExt = 1; bnV = bxV = V; bnVp = bxVp = Vp; bnx = bnx2 = bxx = bxx2 = m; }
                else {
                    __uint128_t a = (__uint128_t)V * bnVp, b = (__uint128_t)bnV * Vp;
                    if (a < b) { bnV = V; bnVp = Vp; bnx = bnx2 = m; } else if (a == b) bnx2 = m;
                    a = (__uint128_t)V * bxVp; b = (__uint128_t)bxV * Vp;
                    if (a > b) { bxV = V; bxVp = Vp; bxx = bxx2 = m; } else if (a == b) bxx2 = m;
                }
            }
            for (int k = 0; k < ncp; k++) if (cp[k] == m) {
                /* E(m): totients <= m with no odd preimage */
                u64 E = 0;
                for (u64 t = 1; 2 * t <= m; t++) if (GETB(T, t) && !GETB(O, t)) {
                    if (E < 20) printf("   no-odd-preimage totient %llu\n", (unsigned long long)(2 * t));
                    E++;
                }
                if (T1 && !O1) E++;
                printf("x=%llu V=%llu V'=%llu E=%llu\n", (unsigned long long)m, (unsigned long long)V,
                       (unsigned long long)Vp, (unsigned long long)E);
                fflush(stdout);
            }
        }
    }
    if (haveExt) {
        printf("min V/V' on [%llu,%llu] = %.15Lf = %llu/%llu at x=%llu..%llu (last tie)\n",
               (unsigned long long)lo, (unsigned long long)hi, (long double)bnV / bnVp,
               (unsigned long long)bnV, (unsigned long long)bnVp, (unsigned long long)bnx, (unsigned long long)bnx2);
        printf("max V/V' on [%llu,%llu] = %.15Lf = %llu/%llu at x=%llu..%llu (last tie)\n",
               (unsigned long long)lo, (unsigned long long)hi, (long double)bxV / bxVp,
               (unsigned long long)bxV, (unsigned long long)bxVp, (unsigned long long)bxx, (unsigned long long)bxx2);
    }
    return 0;
}
