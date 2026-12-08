// Does a Hadamard (or phase) gate in the middle of the circuit ever lower the CNOT count of a CSS state?
// Exhaustive 0-1 BFS over sign-free stabilizer states of n qubits: CNOT costs 1, H (and S with flag) cost 0.
// Then the H-first model (H on any subset, then CNOTs only), BFS over CSS states. For every CSS state compare.
// Usage: midcircuit_bfs N USE_S(0/1)
#include <bits/stdc++.h>
using namespace std;
typedef unsigned __int128 u128;
static int n;

static inline void canon(uint16_t* r) {
    int row = 0;
    for (int b = 2 * n - 1; b >= 0 && row < n; --b) {
        int p = -1;
        for (int i = row; i < n; ++i)
            if (r[i] >> b & 1) { p = i; break; }
        if (p < 0) continue;
        swap(r[row], r[p]);
        for (int i = 0; i < n; ++i)
            if (i != row && (r[i] >> b & 1)) r[i] ^= r[row];
        ++row;
    }
}
static inline u128 pack(const uint16_t* r) {
    u128 k = 0;
    for (int i = 0; i < n; ++i) k |= (u128)r[i] << (16 * i);
    return k;
}
static inline void unpack(u128 k, uint16_t* r) {
    for (int i = 0; i < n; ++i) r[i] = (uint16_t)(k >> (16 * i));
}

struct Table {
    vector<u128> key;
    vector<uint8_t> val;
    size_t mask, cnt = 0;
    explicit Table(int lg) : key(size_t(1) << lg, 0), val(size_t(1) << lg, 255), mask((size_t(1) << lg) - 1) {}
    static inline size_t h(u128 k) {
        uint64_t a = (uint64_t)k, b = (uint64_t)(k >> 64);
        uint64_t x = a * 0x9E3779B97F4A7C15ULL ^ (b + 0x632BE59BD9B4E019ULL) * 0xC2B2AE3D27D4EB4FULL;
        x ^= x >> 29;
        return (size_t)x;
    }
    // returns pointer to the value slot (inserting the key with 255 if absent)
    inline uint8_t* get(u128 k) {
        size_t i = h(k) & mask;
        while (true) {
            if (key[i] == 0) { key[i] = k; ++cnt; return &val[i]; }
            if (key[i] == k) return &val[i];
            i = (i + 1) & mask;
        }
    }
    inline int find(u128 k) const {
        size_t i = h(k) & mask;
        while (true) {
            if (key[i] == 0) return -1;
            if (key[i] == k) return val[i];
            i = (i + 1) & mask;
        }
    }
};

static inline uint16_t cnot_row(uint16_t r, int c, int t) {
    if (r >> c & 1) r ^= (uint16_t)(1u << t);
    if (r >> (n + t) & 1) r ^= (uint16_t)(1u << (n + c));
    return r;
}
static inline uint16_t h_row(uint16_t r, int q) {
    uint16_t x = r >> q & 1, z = r >> (n + q) & 1;
    if (x != z) r ^= (uint16_t)((1u << q) | (1u << (n + q)));
    return r;
}
static inline uint16_t s_row(uint16_t r, int q) {
    if (r >> q & 1) r ^= (uint16_t)(1u << (n + q));
    return r;
}

int main(int argc, char** argv) {
    n = atoi(argv[1]);
    int useS = argc > 2 ? atoi(argv[2]) : 0;
    int lg = n <= 5 ? 20 : (n == 6 ? (useS ? 24 : 20) : 25);
    // ---- general model: 0-1 BFS
    Table G(lg);
    deque<u128> dq;
    uint16_t r[8], q[8];
    for (int i = 0; i < n; ++i) r[i] = (uint16_t)(1u << (n + i));
    canon(r);
    u128 k0 = pack(r);
    *G.get(k0) = 0;
    dq.push_back(k0);
    while (!dq.empty()) {
        u128 k = dq.front();
        dq.pop_front();
        int d = G.find(k);
        unpack(k, r);
        // zero-cost moves
        for (int g = 0; g < n * (useS ? 2 : 1); ++g) {
            int qq = g % n;
            for (int i = 0; i < n; ++i) q[i] = g < n ? h_row(r[i], qq) : s_row(r[i], qq);
            canon(q);
            u128 kk = pack(q);
            uint8_t* v = G.get(kk);
            if (*v > d) { *v = (uint8_t)d; dq.push_front(kk); }
        }
        for (int c = 0; c < n; ++c)
            for (int t = 0; t < n; ++t) {
                if (c == t) continue;
                for (int i = 0; i < n; ++i) q[i] = cnot_row(r[i], c, t);
                canon(q);
                u128 kk = pack(q);
                uint8_t* v = G.get(kk);
                if (*v > d + 1) { *v = (uint8_t)(d + 1); dq.push_back(kk); }
            }
    }
    fprintf(stderr, "general model: %zu states\n", G.cnt);
    // ---- H-first model: BFS over CNOTs from all H_S|0>
    Table F(20);
    vector<u128> cur, nxt;
    for (int S = 0; S < (1 << n); ++S) {
        for (int i = 0; i < n; ++i) r[i] = (S >> i & 1) ? (uint16_t)(1u << i) : (uint16_t)(1u << (n + i));
        canon(r);
        u128 kk = pack(r);
        uint8_t* v = F.get(kk);
        if (*v == 255) { *v = 0; cur.push_back(kk); }
    }
    int d = 0;
    while (!cur.empty()) {
        nxt.clear();
        for (u128 k : cur) {
            unpack(k, r);
            for (int c = 0; c < n; ++c)
                for (int t = 0; t < n; ++t) {
                    if (c == t) continue;
                    for (int i = 0; i < n; ++i) q[i] = cnot_row(r[i], c, t);
                    canon(q);
                    u128 kk = pack(q);
                    uint8_t* v = F.get(kk);
                    if (*v == 255) { *v = (uint8_t)(d + 1); nxt.push_back(kk); }
                }
        }
        swap(cur, nxt);
        ++d;
    }
    fprintf(stderr, "H-first model: %zu CSS states, max CNOT %d\n", F.cnt, d - 1);
    // ---- compare
    map<pair<int, int>, long> hist;
    long better = 0;
    int shown = 0;
    for (size_t i = 0; i <= F.mask; ++i) {
        if (F.key[i] == 0) continue;
        int df = F.val[i], dg = G.find(F.key[i]);
        hist[{df, dg}]++;
        if (dg < df) {
            ++better;
            if (shown < 5) {
                ++shown;
                unpack(F.key[i], r);
                printf("  example: H-first %d, general %d; stabilizer rows (x|z):", df, dg);
                for (int j = 0; j < n; ++j) {
                    printf(" ");
                    for (int b = 0; b < n; ++b) printf("%d", r[j] >> b & 1);
                    printf("|");
                    for (int b = 0; b < n; ++b) printf("%d", r[j] >> (n + b) & 1);
                }
                printf("\n");
            }
        }
    }
    printf("n=%d S=%d: general states %zu, CSS states %zu, CSS states with fewer CNOTs in the general model: %ld\n", n,
           useS, G.cnt, F.cnt, better);
    for (auto& kv : hist) printf("  H-first %d -> general %d : %ld\n", kv.first.first, kv.first.second, kv.second);
    // Steane |0_L> for n = 7: X part = rowspace of the Hamming parity check, Z part = its dual
    if (n == 7) {
        int Hm[3] = {0b1010101, 0b1100110, 0b1111000};
        vector<uint16_t> rows;
        for (int a = 0; a < 3; ++a) rows.push_back((uint16_t)Hm[a]);
        // Z part: basis of the dual of the X part (4 vectors)
        for (int v = 1; v < 128 && (int)rows.size() < 7; ++v) {
            bool orth = true;
            for (int a = 0; a < 3; ++a) orth &= __builtin_parity(v & Hm[a]) == 0;
            if (!orth) continue;
            // independence among chosen z vectors
            vector<uint16_t> zs;
            for (size_t j = 3; j < rows.size(); ++j) zs.push_back(rows[j] >> n);
            zs.push_back((uint16_t)v);
            // rank check
            vector<uint16_t> m = zs;
            int rk = 0;
            for (int b = 6; b >= 0; --b) {
                int p = -1;
                for (int j = rk; j < (int)m.size(); ++j)
                    if (m[j] >> b & 1) { p = j; break; }
                if (p < 0) continue;
                swap(m[rk], m[p]);
                for (int j = 0; j < (int)m.size(); ++j)
                    if (j != rk && (m[j] >> b & 1)) m[j] ^= m[rk];
                ++rk;
            }
            if (rk == (int)zs.size()) rows.push_back((uint16_t)(v << n));
        }
        for (int i = 0; i < 7; ++i) r[i] = rows[i];
        canon(r);
        u128 kk = pack(r);
        printf("Steane |0_L>: H-first %d CNOT, general %d CNOT\n", F.find(kk), G.find(kk));
    }
    return 0;
}
