// classify6.cpp : exact brute-force tools for the classification of point sets of PG(R-1, 2), R <= 6 (Sections 4.3 and 6.2 of the paper).
// A set is a 64-bit mask, bit p = point p (p = 1 .. 2^R - 1 as a binary vector). Everything here is elementary and
// independent of the programs in helper_search/: def(V) = (|V| - R) - rank(lines of V), t_min by enumeration of helper
// sets in increasing size.
//
// Modes (R first)
//   sample   R DMIN DMAX COUNT SEED [CAP=3]  uniform random d-subsets: distribution of min(t_min, CAP)
//   filter  R CAP             stdin masks -> "mask rank def t" with t = min(t_min, CAP) (t = -1 when not spanning)
//   children   R T               stdin masks D (spanning, t_min >= T) -> every D + x with x on a line of D + x,
//                             t_min(D + x) >= T, and x a point of least key among the on-line points of D + x
//                             (key = degree, degrees along its lines, then 4-point relations through the point;
//                             invariant under GL; every class keeps at least one parent, see classes6.py)
//   capchildren R                stdin caps D -> every cap D + x in which x has the least key (number of 4-point relations)
//   stuck  R                 stdin masks D (spanning, def >= 1): for every x with def(D + x) = 0 test whether D + x
//                             has a removable point; prints "STUCK mask x" when it has none; "summary ..." at the end
//   moves   R [CAP=6]         stdin masks D: exact t = t_min(D) and a good move (Section 4.3) found by brute force:
//                             "mask t T x u h" (replace x by h = x + u, t_min drops to t - 1), "mask t A x" (delete x on a
//                             line, t_min stays t) or "mask t NOMOVE"
//   chain  R [CAP=7]         stdin masks D: a whole chain of good moves down to a basis (Lemma 13), i.e. a circuit
//                             with 2(|D| - R) + t CNOTs read backwards: "mask t OK K  m_1 .. m_K  B basis_mask" with
//                             moves "A x y z" (delete x = y + z; forward: new wire, CNOT from y and from z) and
//                             "T x u h" (replace x by h = x + u; forward: CNOT from u onto the wire holding h);
//                             "mask t NOCHAIN ..." when a set of the chain has no good move
// Build: g++ -O3 -std=c++17 -march=native -o classify6.exe classify6.cpp
#include <bits/stdc++.h>
using namespace std;
typedef unsigned long long u64;

static int R = 6, NP = 63;
static u64 ALLM = 0;

struct Basis {
    u64 piv[64];
    int rk;
};

static inline bool ins(Basis &B, u64 v) {
    while (v) {
        int b = __builtin_ctzll(v);
        if (!B.piv[b]) {
            B.piv[b] = v;
            B.rk++;
            return true;
        }
        v ^= B.piv[b];
    }
    return false;
}

static inline int rankR(u64 D) {
    int basis[6] = {0, 0, 0, 0, 0, 0}, rk = 0;
    for (u64 m = D; m; m &= m - 1) {
        int v = __builtin_ctzll(m);
        for (int b = R - 1; b >= 0 && v; --b) {
            if (!((v >> b) & 1)) continue;
            if (!basis[b]) {
                basis[b] = v;
                rk++;
                v = 0;
                break;
            }
            v ^= basis[b];
        }
    }
    return rk;
}

// lines of V u {h} through h; returns the number of them independent of B (and inserts them)
static inline int add_through(Basis &B, u64 V, int h) {
    int added = 0;
    u64 hb = 1ULL << h;
    for (u64 m = V & ~hb; m; m &= m - 1) {
        int x = __builtin_ctzll(m);
        int z = x ^ h;
        if (z > x && ((V >> z) & 1)) added += ins(B, hb | (1ULL << x) | (1ULL << z));
    }
    return added;
}

static void lines_of(Basis &B, u64 D) {
    memset(&B, 0, sizeof(B));
    for (u64 m = D; m; m &= m - 1) {
        int x = __builtin_ctzll(m);
        for (u64 m2 = m & (m - 1); m2; m2 &= m2 - 1) {
            int y = __builtin_ctzll(m2);
            int z = x ^ y;
            if (z > y && ((D >> z) & 1)) ins(B, (1ULL << x) | (1ULL << y) | (1ULL << z));
        }
    }
}

static inline int def_of(u64 V) { // V must span
    Basis B;
    lines_of(B, V);
    return __builtin_popcountll(V) - R - B.rk;
}

static inline int degree(u64 V, int x) {
    int c = 0;
    for (u64 m = V & ~(1ULL << x); m; m &= m - 1) {
        int a = __builtin_ctzll(m);
        int z = a ^ x;
        if (z > a && ((V >> z) & 1)) c++;
    }
    return c;
}

// is there a helper set of size <= k inside hs[start..) that brings def to 0?  (V, B, defv: current set)
static bool reach(const Basis &B, u64 V, int defv, const int *hs, int nh, int start, int k) {
    int maxgain = (__builtin_popcountll(V) + k) / 2 - 1; // a new point lies on at most |V'|/2 lines
    for (int i = start; i < nh; i++) {
        Basis B2 = B;
        int d2 = defv + 1 - add_through(B2, V, hs[i]);
        if (d2 == 0) return true;
        if (k > 1 && d2 <= (k - 1) * maxgain && reach(B2, V | (1ULL << hs[i]), d2, hs, nh, i + 1, k - 1)) return true;
    }
    return false;
}

// is t_min(D) <= k ?   (D spanning)
static bool tmin_le(u64 D, int k) {
    Basis B0;
    lines_of(B0, D);
    int d0 = __builtin_popcountll(D) - R - B0.rk;
    if (d0 == 0) return true;
    if (k <= 0) return false;
    int hs[64], nh = 0;
    for (u64 m = ALLM & ~D; m; m &= m - 1) hs[nh++] = __builtin_ctzll(m);
    return reach(B0, D, d0, hs, nh, 0, k);
}

// min(t_min(D), cap)
static int tmin_cap(u64 D, int cap, int *defD = 0) {
    Basis B0;
    lines_of(B0, D);
    int d0 = __builtin_popcountll(D) - R - B0.rk;
    if (defD) *defD = d0;
    if (d0 == 0) return 0;
    int hs[64], nh = 0;
    for (u64 m = ALLM & ~D; m; m &= m - 1) hs[nh++] = __builtin_ctzll(m);
    for (int k = 1; k < cap; k++)
        if (reach(B0, D, d0, hs, nh, 0, k)) return k;
    return cap;
}

// GL-invariant key of an on-line point x of C
static inline u64 key_of(u64 C, int x, const int *deg) {
    u64 s = 0;
    for (u64 m = C & ~(1ULL << x); m; m &= m - 1) {
        int a = __builtin_ctzll(m);
        int z = a ^ x;
        if (z > a && ((C >> z) & 1)) s += (u64)(deg[a] + deg[z]) * 1000 + (u64)deg[a] * deg[z];
    }
    return ((u64)deg[x] << 40) | s;
}

// second-level key: number of {a, b, c} in C - x with a + b + c = x (4-point relations through x)
static inline int n4_of(u64 C, int x) {
    int pts[64], n = 0, k = 0;
    for (u64 q = C & ~(1ULL << x); q; q &= q - 1) pts[n++] = __builtin_ctzll(q);
    for (int a = 0; a < n; a++)
        for (int b = a + 1; b < n; b++) {
            int c = x ^ pts[a] ^ pts[b];
            if (c > pts[b] && ((C >> c) & 1)) k++;
        }
    return k;
}

static bool read_mask(u64 &D) {
    char buf[256];
    while (fgets(buf, sizeof buf, stdin)) {
        D = strtoull(buf, 0, 10);
        if (D) return true;
    }
    return false;
}

int main(int argc, char **argv) {
    if (argc < 3) return 1;
    string mode = argv[1];
    R = atoi(argv[2]);
    if (R < 2 || R > 6) return 1;
    NP = (1 << R) - 1;
    ALLM = (NP == 63) ? 0xFFFFFFFFFFFFFFFEULL : (((1ULL << (NP + 1)) - 1) & ~1ULL);

    if (mode == "sample") {
        int dmin = atoi(argv[3]), dmax = atoi(argv[4]);
        long count = atol(argv[5]);
        u64 seed = strtoull(argv[6], 0, 10);
        int cap = argc > 7 ? atoi(argv[7]) : 3;
        mt19937_64 rng(seed);
        double G = 1;
        for (int i = 0; i < R; i++) G *= (double)((1ULL << R) - (1ULL << i));
        for (int d = dmin; d <= dmax; d++) {
            vector<long> c(cap + 1, 0);
            long span = 0;
            for (long s = 0; s < count; s++) {
                int p[64];
                for (int i = 0; i < NP; i++) p[i] = i + 1;
                u64 D = 0;
                for (int i = 0; i < d; i++) {
                    int j = i + (int)(rng() % (u64)(NP - i));
                    swap(p[i], p[j]);
                    D |= 1ULL << p[i];
                }
                if (rankR(D) != R) continue;
                span++;
                c[tmin_cap(D, cap)]++;
            }
            double binom = exp(lgamma(NP + 1.0) - lgamma(d + 1.0) - lgamma(NP - d + 1.0));
            printf("d=%2d sample %ld spanning %ld  t:", d, count, span);
            for (int t = 0; t <= cap; t++) printf(" %ld", c[t]);
            printf("  C/|G| %.4g\n", binom / G);
            fflush(stdout);
        }
        return 0;
    }
    if (mode == "filter") {
        int cap = atoi(argv[3]);
        u64 D;
        while (read_mask(D)) {
            int rk = rankR(D), df = -1, t = -1;
            if (rk == R) t = tmin_cap(D, cap, &df);
            printf("%llu %d %d %d\n", D, rk, df, t);
        }
        return 0;
    }
    if (mode == "children") {
        int T = atoi(argv[3]);
        u64 D;
        int deg[64];
        while (read_mask(D)) {
            Basis B0;
            lines_of(B0, D);
            int d0 = __builtin_popcountll(D) - R - B0.rk;
            u64 cand = 0;
            for (u64 m = D; m; m &= m - 1) {
                int a = __builtin_ctzll(m);
                for (u64 m2 = m & (m - 1); m2; m2 &= m2 - 1) cand |= 1ULL << (a ^ __builtin_ctzll(m2));
            }
            cand &= ~D;
            for (u64 m = cand; m; m &= m - 1) {
                int x = __builtin_ctzll(m);
                u64 C = D | (1ULL << x);
                Basis B1 = B0;
                int d1 = d0 + 1 - add_through(B1, D, x);
                if (d1 == 0) continue; // t_min(C) = 0
                if (T >= 2) {
                    int hs[64], nh = 0;
                    for (u64 q = ALLM & ~C; q; q &= q - 1) hs[nh++] = __builtin_ctzll(q);
                    if (reach(B1, C, d1, hs, nh, 0, T - 1)) continue; // t_min(C) <= T - 1
                }
                for (u64 q = C; q; q &= q - 1) {
                    int y = __builtin_ctzll(q);
                    deg[y] = degree(C, y);
                }
                u64 kx = key_of(C, x, deg);
                bool least = true;
                int ties[64], nt = 0;
                for (u64 q = C & ~(1ULL << x); q && least; q &= q - 1) {
                    int y = __builtin_ctzll(q);
                    if (deg[y] < 1) continue;
                    u64 ky = key_of(C, y, deg);
                    if (ky < kx) least = false;
                    else if (ky == kx) ties[nt++] = y;
                }
                if (least && nt) { // ties: compare the second-level key
                    int nx = n4_of(C, x);
                    for (int i = 0; i < nt && least; i++)
                        if (n4_of(C, ties[i]) < nx) least = false;
                }
                if (least) printf("%llu\n", C);
            }
        }
        return 0;
    }
    if (mode == "capchildren") {
        u64 D;
        while (read_mask(D)) {
            u64 bad = D;
            for (u64 m = D; m; m &= m - 1) {
                int a = __builtin_ctzll(m);
                for (u64 m2 = m & (m - 1); m2; m2 &= m2 - 1) bad |= 1ULL << (a ^ __builtin_ctzll(m2));
            }
            for (u64 m = ALLM & ~bad; m; m &= m - 1) {
                int x = __builtin_ctzll(m);
                u64 C = D | (1ULL << x);
                // key(y) = number of {a, b, c} in C - y with a + b + c = y
                int pts[64], n = 0;
                for (u64 q = C; q; q &= q - 1) pts[n++] = __builtin_ctzll(q);
                int kx = -1;
                bool least = true;
                for (int pass = 0; pass < 2 && least; pass++) {
                    for (int i = 0; i < n && least; i++) {
                        int y = pts[i];
                        if ((pass == 0) != (y == x)) continue;
                        int k = 0;
                        for (int a = 0; a < n; a++) {
                            if (pts[a] == y) continue;
                            for (int b = a + 1; b < n; b++) {
                                if (pts[b] == y) continue;
                                int c = y ^ pts[a] ^ pts[b];
                                if (c > pts[b] && ((C >> c) & 1)) k++;
                            }
                        }
                        if (pass == 0) kx = k;
                        else if (k < kx) least = false;
                    }
                }
                if (least) printf("%llu\n", C);
            }
        }
        return 0;
    }
    if (mode == "stuck") {
        u64 D;
        long sets = 0, with_w = 0, wit = 0, hits = 0;
        while (read_mask(D)) {
            sets++;
            Basis B0;
            lines_of(B0, D);
            int d0 = __builtin_popcountll(D) - R - B0.rk;
            bool any = false;
            for (u64 m = ALLM & ~D; m; m &= m - 1) {
                int x = __builtin_ctzll(m);
                Basis B1 = B0;
                if (d0 + 1 - add_through(B1, D, x) != 0) continue;
                any = true;
                wit++;
                u64 V = D | (1ULL << x);
                bool removable = false;
                for (u64 q = V; q && !removable; q &= q - 1) {
                    int y = __builtin_ctzll(q);
                    if (degree(V, y) == 0) continue;
                    if (def_of(V & ~(1ULL << y)) == 0) removable = true;
                }
                if (!removable) {
                    hits++;
                    printf("STUCK %llu %d\n", D, x);
                    fflush(stdout);
                }
            }
            with_w += any;
        }
        printf("summary sets %ld with_one_point_witness %ld witness_points %ld stuck %ld\n", sets, with_w, wit, hits);
        return 0;
    }
    if (mode == "moves") {
        int cap = argc > 3 ? atoi(argv[3]) : 6;
        u64 D;
        while (read_mask(D)) {
            int t = tmin_cap(D, cap);
            if (t >= cap) {
                printf("%llu %d EXCEEDED\n", D, t);
                continue;
            }
            bool found = false;
            if (t >= 1) { // T-: x -> h = x + u, u in D, h not in D, t_min(D - x + h) <= t - 1
                for (u64 m = D; m && !found; m &= m - 1) {
                    int x = __builtin_ctzll(m);
                    u64 Dx = D & ~(1ULL << x);
                    for (u64 m2 = Dx; m2 && !found; m2 &= m2 - 1) {
                        int u = __builtin_ctzll(m2);
                        int h = x ^ u;
                        if ((D >> h) & 1) continue;
                        if (tmin_le(Dx | (1ULL << h), t - 1)) {
                            printf("%llu %d T %d %d %d\n", D, t, x, u, h);
                            found = true;
                        }
                    }
                }
            }
            for (u64 m = D; m && !found; m &= m - 1) { // A-: delete x on a line, t_min(D - x) <= t
                int x = __builtin_ctzll(m);
                if (degree(D, x) == 0) continue;
                if (tmin_le(D & ~(1ULL << x), t)) {
                    printf("%llu %d A %d\n", D, t, x);
                    found = true;
                }
            }
            if (!found) printf("%llu %d NOMOVE\n", D, t);
            fflush(stdout);
        }
        return 0;
    }
    if (mode == "chain") {
        int cap = argc > 3 ? atoi(argv[3]) : 7;
        u64 D;
        while (read_mask(D)) {
            int t = tmin_cap(D, cap);
            if (t >= cap) {
                printf("%llu %d EXCEEDED\n", D, t);
                continue;
            }
            u64 E = D;
            int tau = t;
            vector<array<int, 4>> mv; // kind (0 = A, 1 = T), x, y | u, z | h
            bool ok = true;
            while (__builtin_popcountll(E) > R || tau > 0) {
                bool found = false;
                if (tau >= 1) {
                    for (u64 m = E; m && !found; m &= m - 1) {
                        int x = __builtin_ctzll(m);
                        u64 Ex = E & ~(1ULL << x);
                        for (u64 m2 = Ex; m2 && !found; m2 &= m2 - 1) {
                            int u = __builtin_ctzll(m2);
                            int h = x ^ u;
                            if ((E >> h) & 1) continue;
                            if (tmin_le(Ex | (1ULL << h), tau - 1)) {
                                mv.push_back({1, x, u, h});
                                E = Ex | (1ULL << h);
                                tau--;
                                found = true;
                            }
                        }
                    }
                }
                for (u64 m = E; m && !found; m &= m - 1) {
                    int x = __builtin_ctzll(m);
                    u64 Ex = E & ~(1ULL << x);
                    int y = -1;
                    for (u64 q = Ex; q; q &= q - 1) {
                        int a = __builtin_ctzll(q);
                        if ((Ex >> (a ^ x)) & 1) {
                            y = a;
                            break;
                        }
                    }
                    if (y < 0) continue;
                    if (tmin_le(Ex, tau)) {
                        mv.push_back({0, x, y, y ^ x});
                        E = Ex;
                        found = true;
                    }
                }
                if (!found) {
                    ok = false;
                    break;
                }
            }
            if (!ok) {
                printf("%llu %d NOCHAIN %llu %d\n", D, t, E, tau);
            } else {
                printf("%llu %d OK %d", D, t, (int)mv.size());
                for (auto &m : mv) printf(" %c %d %d %d", m[0] ? 'T' : 'A', m[1], m[2], m[3]);
                printf(" B %llu\n", E);
            }
            fflush(stdout);
        }
        return 0;
    }
    return 1;
}
