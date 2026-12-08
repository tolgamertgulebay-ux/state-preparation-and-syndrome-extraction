// Orbits of GL(5,2) on subsets of PG(4,2) (the 31 nonzero vectors of F_2^5), sizes 0..15, by canonical augmentation.
// canon(D) = minimum over all g in GL(5,2) of the 32-bit mask of g(D) (bit v set <=> point v in the image; v = 1..31).
// Every subset of size s+1 is h(R u {p}) for a representative R of size s, so augmenting every representative by
// every point and canonicalising finds every class of size s+1. Stabiliser sizes give orbit sizes; for every size s
// the orbit sizes must add up to C(31, s) (completeness check, printed).
// Sizes 16..31 are the complements of sizes 15..0 (same orbit sizes). Output (stdout): "s mask stab" per class.
// Build: g++ -O3 -std=c++17 -march=native -pthread orbits5.cpp -o orbits5.exe    Usage: orbits5.exe THREADS
#include <bits/stdc++.h>
using namespace std;
typedef unsigned int u32;
typedef unsigned long long u64;

static vector<array<unsigned char, 5>> GL;   // columns b0..b4 of every invertible matrix

static void build_gl() {
    // b_j must be outside span(b_0..b_{j-1})
    for (int b0 = 1; b0 < 32; b0++) {
        u32 s0 = (1u << 0) | (1u << b0);
        for (int b1 = 1; b1 < 32; b1++) {
            if (s0 >> b1 & 1) continue;
            u32 s1 = s0;
            for (int x = 0; x < 32; x++) if (s0 >> x & 1) s1 |= 1u << (x ^ b1);
            for (int b2 = 1; b2 < 32; b2++) {
                if (s1 >> b2 & 1) continue;
                u32 s2 = s1;
                for (int x = 0; x < 32; x++) if (s1 >> x & 1) s2 |= 1u << (x ^ b2);
                for (int b3 = 1; b3 < 32; b3++) {
                    if (s2 >> b3 & 1) continue;
                    u32 s3 = s2;
                    for (int x = 0; x < 32; x++) if (s2 >> x & 1) s3 |= 1u << (x ^ b3);
                    for (int b4 = 1; b4 < 32; b4++) {
                        if (s3 >> b4 & 1) continue;
                        GL.push_back({(unsigned char)b0, (unsigned char)b1, (unsigned char)b2, (unsigned char)b3,
                                      (unsigned char)b4});
                    }
                }
            }
        }
    }
}

// canonical mask and stabiliser size of the subset given by mask m (bits 1..31)
static pair<u32, u64> canon(u32 m) {
    int pts[32], np = 0;
    for (int v = 1; v < 32; v++) if (m >> v & 1) pts[np++] = v;
    u32 best = 0xFFFFFFFFu;
    u64 cnt = 0;
    unsigned char img[32];
    img[0] = 0;
    for (const auto &g : GL) {
        for (int j = 0; j < 5; j++) {
            int lo = 1 << j;
            for (int x = 0; x < lo; x++) img[lo + x] = img[x] ^ g[j];
        }
        u32 im = 0;
        for (int i = 0; i < np; i++) im |= 1u << img[pts[i]];
        if (im < best) { best = im; cnt = 1; }
        else if (im == best) cnt++;
    }
    return {best, cnt};
}

int main(int argc, char **argv) {
    int T = argc > 1 ? atoi(argv[1]) : 8;
    build_gl();
    fprintf(stderr, "|GL(5,2)| = %zu\n", GL.size());
    const u64 G = GL.size();
    vector<pair<u32, u64>> level = {{0u, G}};    // the empty set, stabiliser = G
    printf("0 0 %llu\n", (unsigned long long)G);
    u64 binom[32][32] = {};
    for (int a = 0; a < 32; a++) { binom[a][0] = 1; for (int b = 1; b <= a; b++) binom[a][b] = binom[a-1][b-1] + (b <= a-1 ? binom[a-1][b] : 0); }
    for (int s = 0; s < 15; s++) {
        // candidates: every representative plus every point not in it
        vector<u32> cand;
        for (auto &rs : level) for (int v = 1; v < 32; v++) if (!(rs.first >> v & 1)) cand.push_back(rs.first | (1u << v));
        sort(cand.begin(), cand.end());
        cand.erase(unique(cand.begin(), cand.end()), cand.end());
        vector<pair<u32, u64>> res(cand.size());
        atomic<size_t> next(0);
        auto worker = [&]() {
            size_t i;
            while ((i = next.fetch_add(1)) < cand.size()) res[i] = canon(cand[i]);
        };
        vector<thread> th;
        for (int t = 0; t < T; t++) th.emplace_back(worker);
        for (auto &x : th) x.join();
        map<u32, u64> uniq;
        for (auto &r : res) uniq[r.first] = r.second;
        level.assign(uniq.begin(), uniq.end());
        u64 tot = 0;
        for (auto &r : level) { tot += G / r.second; printf("%d %u %llu\n", s + 1, r.first, (unsigned long long)r.second); }
        fflush(stdout);
        fprintf(stderr, "s=%d: %zu classes (candidates %zu), sum of orbit sizes %llu, C(31,%d) = %llu %s\n", s + 1, level.size(),
                cand.size(), (unsigned long long)tot, s + 1, (unsigned long long)binom[31][s + 1],
                tot == binom[31][s + 1] ? "complete" : "INCOMPLETE");
    }
    return 0;
}
