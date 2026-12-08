// bfs11: bfs10 (exhaustive optimum of every k-dimensional subspace of GF(2)^n, k <= n/2, indexed BFS, 1 byte per
// state) with the refined bound checked inside. The relation bound is the bound of Theorem 1 of the paper with
// min(t_min, 2) in place of t_min; base = a + d - 2 rank. Where the optimum is above the relation bound, a side is
// "explained" when its relation bound is base + 2, the optimum is base + 3, and no helper set of size 2 brings the
// deficiency to 0 (so t_min >= 3 and the bound of Theorem 1 equals the optimum).
// Pairs are pruned with gain(w1) + gain(w2) + 1 >= def + 2 (a helper outside V + V gains at most
// 1 and only with the other helper; a single helper gains at most def since the relation bound is +2) and then
// checked exactly.
// Only the states that are NOT explained this way go to UNEXPLAINED_FILE ("k opt bound_primal bound_dual rows...").
// Usage: bfs11 N KMIN KMAX THREADS UNEXPLAINED_FILE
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
static std::vector<int> pmList;
static std::vector<uint64_t> pmOffset;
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

static inline uint64_t rank_of(const uint32_t *r) {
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

static inline int ins(uint32_t *piv, uint32_t row) {
    while (row) {
        int h = 31 - __builtin_clz(row);
        if (!piv[h]) { piv[h] = row; return 1; }
        row ^= piv[h];
    }
    return 0;
}

// distinct nonzero values of the forms (sorted), a = number of nonzero forms
static int side_values(const uint32_t *forms, int nf, uint32_t *vals, int &a) {
    int d = 0;
    a = 0;
    for (int i = 0; i < nf; i++) if (forms[i]) {
        a++;
        bool seen = false;
        for (int j = 0; j < d; j++) if (vals[j] == forms[i]) { seen = true; break; }
        if (!seen) vals[d++] = forms[i];
    }
    std::sort(vals, vals + d);
    return d;
}

static int relation_bound(const uint32_t *forms, int nf, int rank) {
    uint32_t vals[16];
    int a;
    int d = side_values(forms, nf, vals, a);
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

// deficiency of V (nv distinct nonzero values, rank `rank`); pos[] maps a value to its index or -1
static int deficiency(const uint32_t *V, int nv, int rank, const int16_t *pos) {
    uint32_t piv[32];
    memset(piv, 0, sizeof(piv));
    int rk = 0;
    for (int i = 0; i < nv; i++) for (int j = 0; j < i; j++) {
        int h = pos[V[i] ^ V[j]];
        if (h >= 0 && h < j) rk += ins(piv, (1u << i) | (1u << j) | (1u << h));
    }
    return nv - rank - rk;
}

// true when no helper set of size <= 2 brings the deficiency of D to 0 (call only when no single helper does)
static bool no_two_helpers(const uint32_t *D, int d, int rank, int16_t *pos) {
    uint32_t V[20];
    for (int i = 0; i < d; i++) { V[i] = D[i]; pos[D[i]] = (int16_t)i; }
    int def0 = deficiency(V, d, rank, pos);
    bool result = true;
    // base triangle basis for gains
    uint32_t piv[32];
    memset(piv, 0, sizeof(piv));
    for (int i = 0; i < d; i++) for (int j = 0; j < i; j++) {
        int h = pos[V[i] ^ V[j]];
        if (h >= 0 && h < j) ins(piv, (1u << i) | (1u << j) | (1u << h));
    }
    uint32_t cand[128];
    int gain[128], nc = 0;
    for (int i = 0; i < d && result; i++) for (int j = 0; j < i; j++) {
        uint32_t w = V[i] ^ V[j];
        if (pos[w] >= 0) continue;
        bool seen = false;
        for (int c = 0; c < nc; c++) if (cand[c] == w) { seen = true; break; }
        if (seen) continue;
        uint32_t ext[32];
        memcpy(ext, piv, sizeof(piv));
        int g = 0;
        for (int a = 0; a < d; a++) for (int b = 0; b < a; b++)
            if ((V[a] ^ V[b]) == w) g += ins(ext, (1u << a) | (1u << b) | (1u << d));
        cand[nc] = w;
        gain[nc] = g;
        nc++;
    }
    for (int x = 0; x < nc && result; x++) for (int y = 0; y < x; y++) {
        if (gain[x] + gain[y] + 1 < def0 + 2) continue;
        V[d] = cand[x]; V[d + 1] = cand[y];
        pos[cand[x]] = (int16_t)d; pos[cand[y]] = (int16_t)(d + 1);
        int df = deficiency(V, d + 2, rank, pos);
        pos[cand[x]] = -1; pos[cand[y]] = -1;
        if (df == 0) { result = false; break; }
    }
    for (int i = 0; i < d; i++) pos[D[i]] = -1;
    return result;
}

static void forms_of(const uint32_t *r, uint32_t *fp, uint32_t *fd, int &nfd) {
    for (int j = 0; j < n; j++) {
        uint32_t v = 0;
        for (int i = 0; i < K; i++) v |= ((r[i] >> j) & 1u) << i;
        fp[j] = v;
    }
    int m = n - K;
    int q[16], c = 0, pm = 0;
    for (int i = 0; i < K; i++) pm |= r[i] & (0u - r[i]);
    for (int b = 0; b < n; b++) if (!(pm >> b & 1)) q[c++] = b;
    nfd = 0;
    for (int i = 0; i < K; i++) {
        uint32_t v = 0;
        for (int j = 0; j < m; j++) v |= ((r[i] >> q[j]) & 1u) << j;
        fd[nfd++] = v;
    }
    for (int j = 0; j < m; j++) fd[nfd++] = 1u << j;
}

// 1 when some side has relation bound base + 2, optimum base + 3, and no helper pair works
static int explained(const uint32_t *r, int opt, int bp, int bd, int16_t *pos) {
    uint32_t fp[16], fd[32];
    int nfd;
    forms_of(r, fp, fd, nfd);
    const uint32_t *forms[2] = {fp, fd};
    int nfs[2] = {n, nfd}, ranks[2] = {K, n - K}, bs[2] = {bp, bd};
    for (int s = 0; s < 2; s++) {
        uint32_t vals[32];
        int a;
        int d = side_values(forms[s], nfs[s], vals, a);
        int base = a + d - 2 * ranks[s];
        if (bs[s] != base + 2 || opt != base + 3) continue;
        if (no_two_helpers(vals, d, ranks[s], pos)) return 1;
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: bfs11 N KMIN KMAX THREADS UNEXPLAINED_FILE\n"); return 1; }
    n = atoi(argv[1]);
    int kmin = atoi(argv[2]), kmax = atoi(argv[3]), T = atoi(argv[4]);
    FILE *mf = fopen(argv[5], "w");
    std::mutex mm;
    for (K = kmin; K <= kmax; K++) {
        build_index();
        std::vector<uint8_t> dist(total, 255);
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
            fflush(stderr);
            if (!found.load()) break;
            d++;
        }
        std::atomic<uint64_t> exact(0), below(0), above(0), unreached(0), expl(0), unexpl(0);
        std::vector<std::atomic<uint64_t>> hist(16);
        for (auto &h : hist) h = 0;
        std::vector<std::thread> th;
        for (int w = 0; w < T; w++) th.emplace_back([&, w]() {
            uint64_t lo = total * w / T, hi = total * (w + 1) / T;
            uint64_t e = 0, b = 0, a = 0, u = 0, ex = 0, ux = 0;
            uint64_t hl[16] = {0};
            uint32_t r[16];
            std::vector<int16_t> pos(1 << 12, -1);
            for (uint64_t x = lo; x < hi; x++) {
                if (dist[x] == 255) { u++; continue; }
                unrank(x, r);
                uint32_t fp[16], fd[32];
                int nfd;
                forms_of(r, fp, fd, nfd);
                int bp = relation_bound(fp, n, K), bd = relation_bound(fd, nfd, n - K);
                int bnd = std::max(bp, bd), opt = dist[x];
                int g = opt - bnd;
                if (g == 0) e++;
                else if (g > 0) a++;
                else b++;
                hl[std::min(15, std::max(0, g + 4))]++;
                if (g == 0) continue;
                if (g > 0 && explained(r, opt, bp, bd, pos.data())) { ex++; continue; }
                ux++;
                std::lock_guard<std::mutex> lk(mm);
                fprintf(mf, "%d %d %d %d", K, opt, bp, bd);
                for (int i = 0; i < K; i++) fprintf(mf, " %u", r[i]);
                fprintf(mf, "\n");
            }
            exact += e; below += b; above += a; unreached += u; expl += ex; unexpl += ux;
            for (int i = 0; i < 16; i++) hist[i] += hl[i];
        });
        for (auto &t : th) t.join();
        fflush(mf);
        printf("k %d states %llu seeds %llu maxdist %d exact %llu opt_above_bound %llu opt_below_bound %llu unreached %llu "
               "explained_by_3_helpers %llu unexplained %llu hist(opt-bound+4)",
               K, (unsigned long long)total, (unsigned long long)seeds, d, (unsigned long long)exact.load(),
               (unsigned long long)above.load(), (unsigned long long)below.load(), (unsigned long long)unreached.load(),
               (unsigned long long)expl.load(), (unsigned long long)unexpl.load());
        for (int i = 0; i < 16; i++) if (hist[i].load()) printf(" %d:%llu", i - 4, (unsigned long long)hist[i].load());
        printf("\n");
        fflush(stdout);
    }
    fclose(mf);
    return 0;
}
