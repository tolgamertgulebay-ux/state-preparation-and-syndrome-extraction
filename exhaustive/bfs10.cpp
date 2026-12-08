// Exhaustive check of the CNOT formula on n qubits (n <= 12): breadth-first search over ALL k-dimensional subspaces
// of GF(2)^n (H on k wires, then CNOTs), k <= n/2 (CNOT reversal: optimum(S) = optimum(S^perp)), with an indexed
// state space: a subspace in reduced row echelon form is ranked by its pivot set (offset) and its free entries, so the
// distances fit in one byte per state (k = 5 on n = 10: 109,221,651 states, 109 MB).
// After the BFS every state gets the relation bound, i.e. the bound of Theorem 1 of the paper with min(t_min, 2) in
// place of t_min, for S and for S-perp (at most one helper is tried), and the result
// max(primal, dual) is compared with the exact optimum.
// Output: stderr progress; stdout one summary line per k ("k K states S maxdist D exact E below B above A hist ...");
// mismatches (optimum != bound) are written to MISMATCH_FILE as "k opt bound_primal bound_dual row_0 .. row_{k-1}".
// Usage: bfs10 N KMIN KMAX THREADS MISMATCH_FILE
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <thread>
#include <vector>
#include <algorithm>

static int n, K;
struct PS { uint64_t offset; int nfree; uint32_t freeMask[16]; int shift[16]; };
static std::vector<int> pmList;            // pivot masks with popcount K, in offset order
static std::vector<uint64_t> pmOffset;      // offset of each mask in pmList
static PS ps[1 << 12];
static uint64_t total;

static void build_index() {
    pmList.clear(); pmOffset.clear();
    uint64_t off = 0;
    for (int pm = 0; pm < (1 << n); pm++) {
        if (__builtin_popcount(pm) != K) continue;
        PS &p = ps[pm];
        p.offset = off;
        int piv[16], c = 0;
        for (int b = 0; b < n; b++) if (pm >> b & 1) piv[c++] = b;
        int nf = 0;
        for (int i = 0; i < K; i++) {
            uint32_t fm = 0;
            for (int col = piv[i] + 1; col < n; col++) if (!(pm >> col & 1)) fm |= 1u << col;
            p.freeMask[i] = fm;
            p.shift[i] = nf;
            nf += __builtin_popcount(fm);
        }
        p.nfree = nf;
        pmList.push_back(pm);
        pmOffset.push_back(off);
        off += 1ull << nf;
    }
    total = off;
}

static inline void canon(uint32_t *r) {
    int lead = 0;
    for (int col = 0; col < n && lead < K; col++) {
        int p = -1;
        for (int j = lead; j < K; j++) if (r[j] >> col & 1) { p = j; break; }
        if (p < 0) continue;
        std::swap(r[lead], r[p]);
        for (int j = 0; j < K; j++) if (j != lead && (r[j] >> col & 1)) r[j] ^= r[lead];
        lead++;
    }
}

static inline uint64_t rank_of(const uint32_t *r) {     // r in RREF, pivots ascending (pivot = lowest set bit)
    int pm = 0;
    for (int i = 0; i < K; i++) pm |= r[i] & (0u - r[i]);
    const PS &p = ps[pm];
    uint64_t x = 0;
    for (int i = 0; i < K; i++) {
        uint32_t fm = p.freeMask[i], v = r[i];
        int b = p.shift[i];
        while (fm) {
            int col = __builtin_ctz(fm);
            fm &= fm - 1;
            x |= (uint64_t)((v >> col) & 1u) << b;
            b++;
        }
    }
    return p.offset + x;
}

static inline void unrank(uint64_t x, uint32_t *r) {
    size_t lo = 0, hi = pmOffset.size();
    while (hi - lo > 1) { size_t mid = (lo + hi) / 2; if (pmOffset[mid] <= x) lo = mid; else hi = mid; }
    int pm = pmList[lo];
    const PS &p = ps[pm];
    uint64_t f = x - p.offset;
    int c = 0;
    for (int b = 0; b < n; b++) if (pm >> b & 1) {
        uint32_t row = 1u << b, fm = p.freeMask[c];
        int s = p.shift[c];
        while (fm) {
            int col = __builtin_ctz(fm);
            fm &= fm - 1;
            if (f >> s & 1) row |= 1u << col;
            s++;
        }
        r[c++] = row;
    }
}

// ---- relation bound: a + d - 2 rank + min(t_min, 2) ----
static inline int ins(uint32_t *piv, uint32_t row) {
    while (row) {
        int h = 31 - __builtin_clz(row);
        if (!piv[h]) { piv[h] = row; return 1; }
        row ^= piv[h];
    }
    return 0;
}

static int relation_bound(const uint32_t *forms, int nf, int rank) {
    uint32_t vals[16];
    int a = 0, d = 0;
    for (int i = 0; i < nf; i++) if (forms[i]) {
        a++;
        bool seen = false;
        for (int j = 0; j < d; j++) if (vals[j] == forms[i]) { seen = true; break; }
        if (!seen) vals[d++] = forms[i];
    }
    std::sort(vals, vals + d);
    int lower = a + d - 2 * rank;
    int need = d - rank;
    if (!need) return lower;
    auto index_of = [&](uint32_t v) -> int {
        for (int i = 0; i < d; i++) if (vals[i] == v) return i;
        return -1;
    };
    uint32_t piv[32];
    memset(piv, 0, sizeof(piv));
    int npiv = 0;
    // pairs grouped by xor value (not present)
    uint32_t pxor[128], ppair[128];
    int np = 0;
    for (int i = 0; i < d; i++) for (int j = 0; j < i; j++) {
        uint32_t x = vals[i] ^ vals[j];
        int h = index_of(x);
        uint32_t pair = (1u << i) | (1u << j);
        if (h < 0) { pxor[np] = x; ppair[np] = pair; np++; }
        else if (h < j) npiv += ins(piv, pair | (1u << h));
    }
    if (npiv == need) return lower;
    int en = need + 1;
    // group by xor value
    bool used[128];
    memset(used, 0, sizeof(used));
    for (int s = 0; s < np; s++) {
        if (used[s]) continue;
        int cnt = 0;
        for (int t = s; t < np; t++) if (pxor[t] == pxor[s]) cnt++;
        if (npiv + cnt < en) { for (int t = s; t < np; t++) if (pxor[t] == pxor[s]) used[t] = true; continue; }
        uint32_t ext[32];
        memcpy(ext, piv, sizeof(piv));
        int ne = npiv;
        for (int t = s; t < np; t++) if (pxor[t] == pxor[s]) { used[t] = true; ne += ins(ext, ppair[t] | (1u << d)); }
        if (ne == en) return lower + 1;
    }
    return lower + 2;
}

static void bounds(const uint32_t *r, int &bp, int &bd) {
    // primal forms: the n columns as K-bit values
    uint32_t f[16];
    for (int j = 0; j < n; j++) {
        uint32_t v = 0;
        for (int i = 0; i < K; i++) v |= ((r[i] >> j) & 1u) << i;
        f[j] = v;
    }
    bp = relation_bound(f, n, K);
    // dual forms: rows of A over the non-pivot columns (m-bit) and the m unit vectors
    int m = n - K;
    int q[16], c = 0, pm = 0;
    for (int i = 0; i < K; i++) pm |= r[i] & (0u - r[i]);
    for (int b = 0; b < n; b++) if (!(pm >> b & 1)) q[c++] = b;
    uint32_t g[16];
    int ng = 0;
    for (int i = 0; i < K; i++) {
        uint32_t v = 0;
        for (int j = 0; j < m; j++) v |= ((r[i] >> q[j]) & 1u) << j;
        g[ng++] = v;
    }
    for (int j = 0; j < m; j++) g[ng++] = 1u << j;
    bd = relation_bound(g, ng, m);
}

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: bfs10 N KMIN KMAX THREADS MISMATCH_FILE\n"); return 1; }
    n = atoi(argv[1]);
    int kmin = atoi(argv[2]), kmax = atoi(argv[3]), T = atoi(argv[4]);
    FILE *mf = fopen(argv[5], "w");
    std::mutex mm;
    for (K = kmin; K <= kmax; K++) {
        build_index();
        std::vector<uint8_t> dist(total, 255);
        // seeds
        std::vector<int> idx(K);
        for (int i = 0; i < K; i++) idx[i] = i;
        uint64_t seeds = 0;
        while (true) {
            uint32_t r[16];
            for (int i = 0; i < K; i++) r[i] = 1u << idx[i];
            if (K) { canon(r); }
            uint64_t x = K ? rank_of(r) : 0;
            if (dist[x] == 255) { dist[x] = 0; seeds++; }
            int i = K - 1;
            while (i >= 0 && idx[i] == n - K + i) i--;
            if (i < 0) break;
            idx[i]++;
            for (int j = i + 1; j < K; j++) idx[j] = idx[j - 1] + 1;
        }
        int d = 0;
        while (true) {
            std::atomic<uint64_t> found(0);
            std::vector<std::thread> th;
            for (int w = 0; w < T; w++) th.emplace_back([&, w]() {
                uint64_t lo = total * w / T, hi = total * (w + 1) / T, loc = 0;
                uint32_t r[16], nr[16];
                for (uint64_t x = lo; x < hi; x++) {
                    if (dist[x] != d) continue;
                    unrank(x, r);
                    for (int c = 0; c < n; c++) for (int t = 0; t < n; t++) {
                        if (c == t) continue;
                        bool ch = false;
                        for (int i = 0; i < K; i++) { nr[i] = r[i] ^ (((r[i] >> c) & 1u) << t); ch |= nr[i] != r[i]; }
                        if (!ch) continue;
                        canon(nr);
                        uint64_t y = rank_of(nr);
                        if (dist[y] == 255) { dist[y] = (uint8_t)(d + 1); loc++; }
                    }
                }
                found += loc;
            });
            for (auto &t : th) t.join();
            fprintf(stderr, "n=%d k=%d level %d -> new %llu\n", n, K, d + 1, (unsigned long long)found.load());
            if (!found.load()) break;
            d++;
        }
        // check the relation bound on every state
        std::atomic<uint64_t> exact(0), below(0), above(0), unreached(0);
        std::vector<std::atomic<uint64_t>> hist(16);
        for (auto &h : hist) h = 0;
        std::vector<std::thread> th;
        for (int w = 0; w < T; w++) th.emplace_back([&, w]() {
            uint64_t lo = total * w / T, hi = total * (w + 1) / T;
            uint64_t e = 0, b = 0, a = 0, u = 0;
            uint64_t hl[16] = {0};
            uint32_t r[16];
            for (uint64_t x = lo; x < hi; x++) {
                if (dist[x] == 255) { u++; continue; }
                unrank(x, r);
                int bp, bd;
                bounds(r, bp, bd);
                int bnd = std::max(bp, bd), opt = dist[x];
                int g = opt - bnd;
                if (g == 0) e++;
                else if (g > 0) a++;
                else b++;
                hl[std::min(15, std::max(0, g + 4))]++;
                if (g != 0) {
                    std::lock_guard<std::mutex> lk(mm);
                    fprintf(mf, "%d %d %d %d", K, opt, bp, bd);
                    for (int i = 0; i < K; i++) fprintf(mf, " %u", r[i]);
                    fprintf(mf, "\n");
                }
            }
            exact += e; below += b; above += a; unreached += u;
            for (int i = 0; i < 16; i++) hist[i] += hl[i];
        });
        for (auto &t : th) t.join();
        fflush(mf);
        printf("k %d states %llu seeds %llu maxdist %d exact %llu opt_above_bound %llu opt_below_bound %llu unreached %llu hist(opt-bound+4)",
               K, (unsigned long long)total, (unsigned long long)seeds, d, (unsigned long long)exact.load(),
               (unsigned long long)above.load(), (unsigned long long)below.load(), (unsigned long long)unreached.load());
        for (int i = 0; i < 16; i++) if (hist[i].load()) printf(" %d:%llu", i - 4, (unsigned long long)hist[i].load());
        printf("\n");
        fflush(stdout);
    }
    fclose(mf);
    return 0;
}
