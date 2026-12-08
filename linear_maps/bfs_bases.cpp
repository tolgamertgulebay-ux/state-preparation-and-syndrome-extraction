// Exact minimal CNOT count for every linear reversible target with the output order free, for small n:
// breadth-first search over bases of F_2^n taken as SETS, modulo coordinate permutations (S_n), from the standard
// basis E. A move replaces one element x of the basis by x + y (y another element), i.e. one CNOT.
// Coordinate permutations map E to E and moves to moves, so the distance is constant on orbits.
// Output (stdout): one line per orbit "v_1 .. v_n dist orbit_size" (v sorted, the lexicographically smallest image);
// stderr: layer sizes. Usage: bfs_bases n   (n <= 7; n = 6 takes about a minute)
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <unordered_map>
#include <vector>
using namespace std;

static int n;
static vector<array<uint8_t, 128>> P;

static inline uint64_t pack(const uint8_t *a) {
    uint64_t k = 0;
    for (int i = 0; i < n; i++) k |= (uint64_t)a[i] << (8 * i);
    return k;
}

static inline void srt(uint8_t *b) {
    for (int i = 1; i < n; i++) {
        uint8_t x = b[i];
        int j = i - 1;
        while (j >= 0 && b[j] > x) { b[j + 1] = b[j]; j--; }
        b[j + 1] = x;
    }
}

static uint64_t canon(const uint8_t *a) {
    uint64_t best = UINT64_MAX;
    uint8_t b[8];
    for (auto &p : P) {
        for (int i = 0; i < n; i++) b[i] = p[a[i]];
        srt(b);
        // compare lexicographically on the sorted tuple: pack with the FIRST element most significant
        uint64_t k = 0;
        for (int i = 0; i < n; i++) k = (k << 8) | b[i];
        if (k < best) best = k;
    }
    return best;
}

static void unpack(uint64_t k, uint8_t *a) {
    for (int i = n - 1; i >= 0; i--) { a[i] = k & 255; k >>= 8; }
}

int main(int argc, char **argv) {
    n = argc > 1 ? atoi(argv[1]) : 4;
    vector<int> perm(n);
    for (int i = 0; i < n; i++) perm[i] = i;
    do {
        array<uint8_t, 128> m{};
        for (int v = 0; v < (1 << n); v++) {
            int w = 0;
            for (int i = 0; i < n; i++)
                if ((v >> i) & 1) w |= 1 << perm[i];
            m[v] = (uint8_t)w;
        }
        P.push_back(m);
    } while (next_permutation(perm.begin(), perm.end()));
    uint8_t e[8];
    for (int i = 0; i < n; i++) e[i] = (uint8_t)(1 << i);
    srt(e);
    uint64_t s0 = canon(e);
    unordered_map<uint64_t, int> dist;
    dist.reserve(1 << 20);
    dist[s0] = 0;
    vector<uint64_t> frontier{s0};
    int d = 0;
    while (!frontier.empty()) {
        fprintf(stderr, "layer %d: %zu orbits\n", d, frontier.size());
        vector<uint64_t> nxt;
        for (uint64_t s : frontier) {
            uint8_t a[8], b[8];
            unpack(s, a);
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++) {
                    if (i == j) continue;
                    for (int q = 0; q < n; q++) b[q] = a[q];
                    b[i] ^= a[j];
                    uint64_t c = canon(b);
                    if (dist.find(c) == dist.end()) {
                        dist[c] = d + 1;
                        nxt.push_back(c);
                    }
                }
        }
        frontier.swap(nxt);
        d++;
    }
    // orbit sizes and output
    long long total = 0;
    for (auto &kv : dist) {
        uint8_t a[8], b[8];
        unpack(kv.first, a);
        vector<uint64_t> imgs;
        imgs.reserve(P.size());
        for (auto &p : P) {
            for (int i = 0; i < n; i++) b[i] = p[a[i]];
            srt(b);
            uint64_t k = 0;
            for (int i = 0; i < n; i++) k = (k << 8) | b[i];
            imgs.push_back(k);
        }
        sort(imgs.begin(), imgs.end());
        long long sz = unique(imgs.begin(), imgs.end()) - imgs.begin();
        total += sz;
        for (int i = 0; i < n; i++) printf("%d ", a[i]);
        printf("%d %lld\n", kv.second, sz);
    }
    fprintf(stderr, "orbits %zu bases %lld\n", dist.size(), total);
    return 0;
}
