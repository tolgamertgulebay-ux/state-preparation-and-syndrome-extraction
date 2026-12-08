// independent6.cpp : second, separately written implementation of the three quantities behind the rank 6
// classification (Section 6.2 of the paper): def, exact t_min and the stuck test. It shares no code with classify6.cpp and uses
// different algorithms on purpose:
//   * lines come from a table of all lines of PG(R-1,2)            (classify6.cpp: XOR of point pairs),
//   * ranks by Gaussian elimination of a dense row array with highest-bit pivots, rebuilt from scratch for every set
//                                                                    (classify6.cpp: incremental basis, lowest-bit pivots),
//   * t_min by plain enumeration of ALL helper sets of size 1, 2, ... with no pruning rule at all,
//   * the rank of the point set is computed, not assumed.
// Definitions (Section 2.2): def(V) = |V| - rank(V) - rank(lines of V);  t_min(D) = least |W|, W disjoint from D,
// with def(D u W) = 0. Stuck test: for every point x outside D with def(D + x) = 0, the set V = D + x must have a point
// y on a line of V with def(V - y) = 0; a set V without such a point is counted as "stuck".
// stdin: one mask per line (bit p = point p).   stdout: "mask rank def t one_point_helpers stuck_sets"
//        (t = -1 when t_min > TMAX)
// Usage: independent6.exe R [TMAX=5]        Build: g++ -O3 -std=c++17 -march=native -o independent6.exe independent6.cpp
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <utility>
#include <vector>
typedef uint64_t u64;

static int R = 6, NP = 63;
struct Line {
    int a, b, c;
    u64 m;
};
static std::vector<Line> LINES;
static std::vector<int> THROUGH[64];

static int rank_rows(u64 *rows, int n) {
    int rk = 0;
    for (int bit = 63; bit >= 0 && rk < n; --bit) {
        int p = -1;
        for (int i = rk; i < n; i++)
            if ((rows[i] >> bit) & 1) {
                p = i;
                break;
            }
        if (p < 0) continue;
        std::swap(rows[rk], rows[p]);
        for (int i = rk + 1; i < n; i++)
            if ((rows[i] >> bit) & 1) rows[i] ^= rows[rk];
        rk++;
    }
    return rk;
}

static int point_rank(u64 V) {
    u64 rows[64];
    int n = 0;
    for (int p = 1; p <= NP; p++)
        if ((V >> p) & 1) rows[n++] = (u64)p;
    return rank_rows(rows, n);
}

static int deficiency(u64 V) {
    static u64 rows[700];
    int n = 0;
    for (const Line &l : LINES)
        if ((V & l.m) == l.m) rows[n++] = l.m;
    int tri = rank_rows(rows, n);
    int pts = 0;
    for (int p = 1; p <= NP; p++) pts += (int)((V >> p) & 1);
    return pts - point_rank(V) - tri;
}

static bool on_a_line(u64 V, int y) {
    for (int i : THROUGH[y])
        if ((V & LINES[i].m) == LINES[i].m) return true;
    return false;
}

// is there a helper set of exactly k further points (taken from hs[start..]) that brings the deficiency to 0 ?
static bool some_set(u64 cur, const std::vector<int> &hs, int k, int start) {
    if (k == 0) return deficiency(cur) == 0;
    for (int i = start; i + k <= (int)hs.size(); i++)
        if (some_set(cur | (1ULL << hs[i]), hs, k - 1, i + 1)) return true;
    return false;
}

int main(int argc, char **argv) {
    if (argc < 2) return 1;
    R = atoi(argv[1]);
    if (R < 2 || R > 6) return 1;
    int tmax = argc > 2 ? atoi(argv[2]) : 5;
    NP = (1 << R) - 1;
    for (int a = 1; a <= NP; a++)
        for (int b = a + 1; b <= NP; b++) {
            int c = a ^ b;
            if (c > b) {
                Line l{a, b, c, (1ULL << a) | (1ULL << b) | (1ULL << c)};
                THROUGH[a].push_back((int)LINES.size());
                THROUGH[b].push_back((int)LINES.size());
                THROUGH[c].push_back((int)LINES.size());
                LINES.push_back(l);
            }
        }
    char buf[256];
    while (fgets(buf, sizeof buf, stdin)) {
        u64 D = strtoull(buf, 0, 10);
        if (!D) continue;
        int rk = point_rank(D), df = deficiency(D), t = -1;
        std::vector<int> hs;
        for (int p = 1; p <= NP; p++)
            if (!((D >> p) & 1)) hs.push_back(p);
        if (df == 0) t = 0;
        else
            for (int k = 1; k <= tmax && t < 0; k++)
                if (some_set(D, hs, k, 0)) t = k;
        long wit = 0, hits = 0;
        if (df > 0)
            for (int x : hs) {
                u64 V = D | (1ULL << x);
                if (deficiency(V) != 0) continue;
                wit++;
                bool removable = false;
                for (int y = 1; y <= NP && !removable; y++) {
                    if (!((V >> y) & 1) || !on_a_line(V, y)) continue;
                    if (deficiency(V & ~(1ULL << y)) == 0) removable = true;
                }
                if (!removable) hits++;
            }
        printf("%llu %d %d %d %ld %ld\n", (unsigned long long)D, rk, df, t, wit, hits);
    }
    return 0;
}
