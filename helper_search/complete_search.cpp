// C++ port of helper_bound.CompleteSearch (same recursion, prunings, case-B handling and node counting).
// Least size t <= tmax of a helper set W (disjoint from D) with deficiency(D u W) = 0, where
// deficiency(V) = |V| - r - rank(triangles of V); certified when case B never had to be skipped.
//   * Recursion (Section 9.2 of the paper): in a smallest set some helper lies in V + V (case A), unless case B holds.
//   * Case B needs def(V) + s <= C(s, 2); K4 enumeration at s = 4 (r <= 16); Mantel bound at a triangle-free root.
//   * Prunings: top-k pair counts + C(left, 2) >= dfc + left; last level needs count >= dfc + 1; visited sets skipped
//     (128-bit Zobrist keys; the table is cleared when full, which only costs repeated work).
// stdin: r d D_1 .. D_d tmax node_cap [mode]      (mode 1: candidates ordered by gain; default 0)
// stdout: t T certified C timeout X def0 E nodes N uncertified U mantel M k4 K tge A certge B tcert C2 witness w_1 .. w_t
//         (T = tmax + 1 when no helper set of size <= tmax exists; timeout 1 when the node cap was reached)
// Build: g++ -O3 -std=c++17 -march=native -o complete_search.exe complete_search.cpp
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <vector>
#include <algorithm>
#include <unordered_map>
using namespace std;
typedef uint32_t u32;
typedef uint64_t u64;
typedef unsigned __int128 u128;

static int R, d0;
static vector<u32> V;               // D then helpers
static vector<u64> mem;             // membership bitset over GF(2)^R
static inline bool member(u32 x) { return (mem[x >> 6] >> (x & 63)) & 1; }
static inline void setm(u32 x, bool on) { if (on) mem[x >> 6] |= 1ull << (x & 63); else mem[x >> 6] &= ~(1ull << (x & 63)); }
static inline int hb(u128 v) { u64 hi = (u64)(v >> 64); return hi ? 127 - __builtin_clzll(hi) : 63 - __builtin_clzll((u64)v); }

static u128 piv[128];
static vector<int> undo;            // pivot slots set (for undo)
static bool ins(u128 v) {
    while (v) {
        int h = hb(v);
        if (!piv[h]) { piv[h] = v; undo.push_back(h); return true; }
        v ^= piv[h];
    }
    return false;
}

static u64 splitmix(u64 x) { x += 0x9E3779B97F4A7C15ull; x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ull; x = (x ^ (x >> 27)) * 0x94D049BB133111EBull; return x ^ (x >> 31); }
struct Key { u64 a, b; };
static vector<Key> seen; static vector<uint8_t> used; static u64 seenCap, seenN;
static bool seen_insert(u64 a, u64 b) {      // true if newly inserted
    if (seenN * 10 > seenCap * 7) { fill(used.begin(), used.end(), 0); seenN = 0; }
    u64 i = a & (seenCap - 1);
    while (used[i]) {
        if (seen[i].a == a && seen[i].b == b) return false;
        i = (i + 1) & (seenCap - 1);
    }
    used[i] = 1; seen[i] = {a, b}; seenN++;
    return true;
}

static long long nodes = 0, cap, uncertified = 0, mantel = 0, k4runs = 0;
static bool timeout = false, rootTriFree;
static vector<u32> found;
static u64 za = 0, zb = 0;          // Zobrist key of the current helper set

static int deficiency(const vector<u32> &VV) {
    unordered_map<u32, int> idx;
    for (int i = 0; i < (int)VV.size(); i++) idx[VV[i]] = i;
    vector<u128> pv(128, 0);
    int rank = 0;
    for (int i = 0; i < (int)VV.size(); i++) for (int j = 0; j < i; j++) {
        auto it = idx.find(VV[i] ^ VV[j]);
        if (it == idx.end() || it->second >= j) continue;
        u128 v = ((u128)1 << i) | ((u128)1 << j) | ((u128)1 << it->second);
        while (v) { int h = hb(v); if (!pv[h]) { pv[h] = v; rank++; break; } v ^= pv[h]; }
    }
    return (int)VV.size() - R - rank;
}

static bool k4_at() {
    if (R > 16) { uncertified++; return false; }
    k4runs++;
    int n = V.size();
    vector<uint8_t> bad(1u << R, 0);
    bad[0] = 1;
    for (int i = 0; i < n; i++) { bad[V[i]] = 1; for (int j = 0; j < i; j++) bad[V[i] ^ V[j]] = 1; }
    for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) for (int c = b + 1; c < n; c++) {
        u32 x2 = V[a], x3 = V[b], x4 = V[c];
        if (member(x2 ^ x3) + member(x2 ^ x4) + member(x3 ^ x4) < 2) continue;
        for (u32 u = 1; u < (1u << R); u++) {
            u32 W[4] = {u, u ^ x2, u ^ x3, u ^ x4};
            bool ok = true;
            for (u32 w : W) if (bad[w]) { ok = false; break; }
            if (!ok) continue;
            vector<u32> VV = V;
            for (u32 w : W) VV.push_back(w);
            if (deficiency(VV) == 0) { found.assign(V.begin() + d0, V.end()); for (u32 w : W) found.push_back(w); return true; }
        }
    }
    return false;
}

static bool useTab;
static int gainMode = 0;
static vector<u32> stampTab; static vector<int> slotTab; static u32 stampNow = 0;
static unordered_map<u32, pair<u32, int>> slotMap;

static bool mantel_rules_out(int dfc, int s) {
    int e = s * s / 4;
    return e + (s * (s - 1) / 2 - e) / 3 < dfc + s;
}

static bool dfs(int dfc, int left) {
    if (dfc == 0) { found.assign(V.begin() + d0, V.end()); return true; }
    if (left == 0) return false;
    bool atRoot = (int)V.size() == d0;
    if (left >= 4 && dfc + left <= left * (left - 1) / 2) {
        if (atRoot && rootTriFree && mantel_rules_out(dfc, left)) mantel++;
        else if (left == 4) { if (k4_at()) return true; }
        else uncertified++;
    }
    nodes++;
    if (nodes > cap) { timeout = true; return false; }
    // candidates: w = V[i] ^ V[j] outside V, with their index pairs (slot table with stamps; flat pair storage)
    int n = V.size();
    vector<u32> cw; vector<int> ccount; vector<int> pslot; vector<pair<int, int>> pij;
    pslot.reserve(n * n / 2); pij.reserve(n * n / 2);
    u32 st = ++stampNow;
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) {
        u32 w = V[i] ^ V[j];
        if (member(w)) continue;
        int s;
        if (useTab) {
            if (stampTab[w] != st) { stampTab[w] = st; slotTab[w] = cw.size(); cw.push_back(w); ccount.push_back(0); }
            s = slotTab[w];
        } else {
            auto it = slotMap.find(w);
            if (it == slotMap.end() || it->second.first != st) { slotMap[w] = {st, (int)cw.size()}; s = cw.size(); cw.push_back(w); ccount.push_back(0); }
            else s = it->second.second;
        }
        ccount[s]++; pslot.push_back(s); pij.push_back({i, j});
    }
    if (cw.empty()) return false;
    int C = cw.size();
    vector<int> off(C + 1, 0);
    for (int s = 0; s < C; s++) off[s + 1] = off[s] + ccount[s];
    vector<pair<int, int>> grouped(pij.size());
    { vector<int> fillp(off.begin(), off.end() - 1); for (size_t q = 0; q < pij.size(); q++) grouped[fillp[pslot[q]]++] = pij[q]; }
    // key = pair count (mode 0, as in Python) or the rank gain if the candidate were added now (mode 1; a helper
    // added s levels later gains at most this + s, since a larger triangle span only lowers the gain of the same pairs)
    vector<int> key(ccount);
    if (gainMode) {
        for (int s = 0; s < C; s++) {
            size_t u0 = undo.size();
            int g = 0;
            for (int q = off[s]; q < off[s + 1]; q++)
                g += ins(((u128)1 << grouped[q].first) | ((u128)1 << grouped[q].second) | ((u128)1 << n));
            while (undo.size() > u0) { piv[undo.back()] = 0; undo.pop_back(); }
            key[s] = g;
        }
    }
    // order by key descending, ties in first-appearance order (counting sort)
    int maxc = 0;
    for (int s = 0; s < C; s++) maxc = max(maxc, key[s]);
    vector<int> ord; ord.reserve(C);
    { vector<int> bucketStart(maxc + 2, 0);
      for (int s = 0; s < C; s++) bucketStart[maxc - key[s] + 1]++;
      for (int b = 1; b <= maxc + 1; b++) bucketStart[b] += bucketStart[b - 1];
      ord.assign(C, 0);
      for (int s = 0; s < C; s++) ord[bucketStart[maxc - key[s]]++] = s; }
    long long top = 0;
    for (int k = 0; k < left && k < C; k++) top += key[ord[k]];
    if (top + (long long)left * (left - 1) / 2 < dfc + left) return false;
    for (int k : ord) {
        int cnt = key[k];
        if (left == 1 && cnt < dfc + 1) break;
        u32 w = cw[k];
        u64 ha = za ^ splitmix(w), hbk = zb ^ splitmix((u64)w * 0x100000001B3ull + 0x632BE59BD9B4E019ull);
        if (left >= 2 && !seen_insert(ha, hbk)) continue;
        int newi = n;
        size_t u0 = undo.size();
        int gain = 0;
        for (int q = off[k]; q < off[k + 1]; q++)
            gain += ins(((u128)1 << grouped[q].first) | ((u128)1 << grouped[q].second) | ((u128)1 << newi));
        V.push_back(w); setm(w, true);
        u64 sa = za, sb = zb; za = ha; zb = hbk;
        bool res = dfs(dfc + 1 - gain, left - 1);
        za = sa; zb = sb;
        V.pop_back(); setm(w, false);
        while (undo.size() > u0) { piv[undo.back()] = 0; undo.pop_back(); }
        if (res) return true;
        if (timeout) return false;
    }
    return false;
}

int main() {
    if (scanf("%d %d", &R, &d0) != 2) return 1;
    V.resize(d0);
    for (int i = 0; i < d0; i++) { unsigned x; if (scanf("%u", &x) != 1) return 1; V[i] = x; }
    int tmax; long long ncap;
    if (scanf("%d %lld", &tmax, &ncap) != 2) return 1;
    if (scanf("%d", &gainMode) != 1) gainMode = 0;
    cap = ncap;
    if (d0 + tmax > 128) { printf("error too many values for 128-bit triangles\n"); return 1; }
    mem.assign(((size_t)1 << R) / 64 + 1, 0);
    useTab = R <= 26;
    if (useTab) { stampTab.assign((size_t)1 << R, 0); slotTab.assign((size_t)1 << R, 0); }
    for (u32 v : V) setm(v, true);
    // root triangle basis (as base_data: i > j > h)
    unordered_map<u32, int> idx;
    for (int i = 0; i < d0; i++) idx[V[i]] = i;
    for (int i = 0; i < d0; i++) for (int j = 0; j < i; j++) {
        auto it = idx.find(V[i] ^ V[j]);
        if (it != idx.end() && it->second < j) ins(((u128)1 << i) | ((u128)1 << j) | ((u128)1 << it->second));
    }
    undo.clear();
    int rank0 = 0;
    for (int h = 0; h < 128; h++) if (piv[h]) rank0++;
    rootTriFree = rank0 == 0;
    int def0 = d0 - R - rank0;
    seenCap = 1ull << 24; seen.resize(seenCap); used.assign(seenCap, 0); seenN = 0;
    int t = tmax + 1, lastDone = 0, certDone = 0;
    long long uncDone = 0;
    if (def0 == 0) t = 0;
    else for (int tt = 1; tt <= tmax; tt++) {
        fill(used.begin(), used.end(), 0); seenN = 0;
        if (dfs(def0, tt)) { t = tt; break; }
        if (timeout) break;
        lastDone = tt; uncDone = uncertified;
        if (uncertified == 0) certDone = tt;
        fprintf(stderr, "no helper set of size %d (nodes so far %lld, uncertified %lld)\n", tt, nodes, uncertified);
    }
    // on a timeout, sizes 1..lastDone are refuted: t >= lastDone + 1 (certified if no case B was skipped there)
    // tcert: every size below it was refuted with no case B skipped (a certified bound t >= tcert)
    printf("t %d certified %d timeout %d def0 %d nodes %lld uncertified %lld mantel %lld k4 %lld tge %d certge %d tcert %d witness",
           timeout ? -1 : t, uncertified == 0 ? 1 : 0, timeout ? 1 : 0, def0, nodes, uncertified, mantel, k4runs,
           lastDone + 1, uncDone == 0 ? 1 : 0, certDone + 1);
    for (u32 w : found) printf(" %u", w);
    printf("\n");
    return 0;
}
