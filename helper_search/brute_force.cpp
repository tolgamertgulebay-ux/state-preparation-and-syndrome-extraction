// Independent brute force for the least number of helpers (no lemma, no pruning beyond exact algebra).
// Input lines: "r d v_1 ... v_d tmax". For s = 0..tmax, tries EVERY set W of s nonzero vectors outside D and reports
// the least s with def(D u W) = 0, where def(V) = |V| - r - rank(lines of V). Prints "s examined" (s = tmax + 1
// when no such set exists), where examined is the number of sets tried. Needs d + tmax <= 64 and r <= 20.
// Build: g++ -O3 -std=c++17 -march=native -o brute_force.exe brute_force.cpp
#include <cstdint>
#include <cstdio>
#include <vector>
#include <algorithm>

typedef unsigned long long u64;

struct Basis {
    u64 piv[64];
    int rank = 0;
    Basis() { for (int i = 0; i < 64; i++) piv[i] = 0; }
    bool insert(u64 v) {
        while (v) {
            int h = 63 - __builtin_clzll(v);
            if (!piv[h]) { piv[h] = v; rank++; return true; }
            v ^= piv[h];
        }
        return false;
    }
};

int main() {
    int r, d;
    while (scanf("%d %d", &r, &d) == 2) {
        std::vector<int> D(d);
        for (int i = 0; i < d; i++) scanf("%d", &D[i]);
        int tmax;
        scanf("%d", &tmax);
        int N = 1 << r;
        std::vector<int> where(N, -1);               // index of a value in V, or -1
        for (int i = 0; i < d; i++) where[D[i]] = i;
        Basis base;
        for (int i = 0; i < d; i++)
            for (int j = 0; j < i; j++) {
                int x = D[i] ^ D[j];
                int h = where[x];
                if (h >= 0 && h < j) base.insert((1ULL << i) | (1ULL << j) | (1ULL << h));
            }
        std::vector<int> comp;
        for (int v = 1; v < N; v++) if (where[v] < 0) comp.push_back(v);
        int answer = tmax + 1;
        long long examined = 0;
        if (d - r - base.rank == 0) answer = 0;
        for (int s = 1; s <= tmax && answer > tmax; s++) {
            std::vector<int> idx(s);
            for (int i = 0; i < s; i++) idx[i] = i;
            int C = comp.size();
            if (s > C) break;
            bool found = false;
            while (true) {
                examined++;
                // place helpers at indices d .. d+s-1
                for (int i = 0; i < s; i++) where[comp[idx[i]]] = d + i;
                Basis b = base;
                int need = d + s - r;
                // every triangle containing at least one helper, counted once: its largest index is a helper hi,
                // the other two members have smaller indices
                for (int i = 0; i < s && b.rank < need; i++) {
                    int hi = d + i, w = comp[idx[i]];
                    for (int x = 0; x < hi; x++) {
                        int vx = x < d ? D[x] : comp[idx[x - d]];
                        int y = where[w ^ vx];
                        if (y >= 0 && y < x) b.insert((1ULL << hi) | (1ULL << x) | (1ULL << y));
                    }
                }
                bool ok = b.rank == need;
                for (int i = 0; i < s; i++) where[comp[idx[i]]] = -1;
                if (ok) { found = true; break; }
                int k = s - 1;
                while (k >= 0 && idx[k] == C - s + k) k--;
                if (k < 0) break;
                idx[k]++;
                for (int j = k + 1; j < s; j++) idx[j] = idx[j - 1] + 1;
            }
            if (found) answer = s;
        }
        printf("%d %lld\n", answer, examined);
        fflush(stdout);
    }
    return 0;
}
