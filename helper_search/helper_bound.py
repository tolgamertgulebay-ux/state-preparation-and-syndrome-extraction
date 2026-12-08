"""Search for the least number of helpers t_min of a spanning point set (Section 9.2 of the paper).

Setting. D is a list of distinct nonzero vectors of GF(2)^r, written as integers, that spans GF(2)^r. A line of a set V
is a triple {x, y, z} of elements of V with x + y + z = 0 (the code calls it a "triangle"); the deficiency is
def(V) = |V| - r - rank(lines of V) >= 0 (Section 2.2). A witness is a set W of points outside D with def(D u W) = 0;
its elements are helpers, and t_min(D) is the least size of a witness (the code writes t_r). By Theorem 1 a CNOT
circuit that prepares a state with point set D on a nonzero wires has at least a + d - 2r + t_min(D) gates, d = |D|.

Dichotomy used by the search. Let W be a minimum witness of a spanning set X, s = |W| >= 1. Either
 (A) some helper w is the sum of two points of X; then W - w is a minimum witness of X + w, and the search continues
     with X + w for every such candidate w; or
 (B) no helper is the sum of two points of X; then every line of X u W that is not a line of X contains at least two
     helpers. There are at most s(s - 1)/2 such lines and they have to raise the rank of the lines by def(X) + s, so
     (B) is impossible if s(s - 3)/2 < def(X), in particular for s <= 3. If X has no line, the pairs of helpers whose
     sum lies in X form a graph without triangles (at most s^2/4 edges, Mantel's theorem), which sharpens the count.
     For s = 4 the remaining configurations are enumerated directly (_k4, _k4_at).
A node at which (B) is excluded in none of these ways is counted in `uncertified`. A run that finds no witness of size
<= tmax and ends with uncertified = 0 proves t_min >= tmax + 1.

Contents. RelSearch: witnesses of size at most 4. CompleteSearch: any size, with the certificate flag described above.
brute_t_rel: enumeration of all helper sets (reference for small r). The program complete_search.cpp is a second
implementation of CompleteSearch.
"""
import itertools
from collections import defaultdict


def _ins(piv, v):
    while v:
        h = v.bit_length() - 1
        if h not in piv:
            piv[h] = v
            return True
        v ^= piv[h]
    return False


def base_data(D):
    """Triangle basis of D and, for every sum x + y outside D, the index pairs that produce it."""
    idx = {v: i for i, v in enumerate(D)}
    piv = {}
    pairs = defaultdict(list)
    for i, v in enumerate(D):
        for j in range(i):
            x = v ^ D[j]
            h = idx.get(x)
            if h is None:
                pairs[x].append((j, i))
            elif h < j:
                _ins(piv, (1 << i) | (1 << j) | (1 << h))
    return idx, piv, pairs


def deficiency(V, r):
    idx, piv, _ = base_data(V)
    return len(V) - r - len(piv)


class RelSearch:
    """t_r by iterative deepening over helper sets built as in case (A) (exact for t_r <= 3).

    Level by level a helper w outside the current set V with w = x + y (x, y in V) is added; its new triangles are the
    pairs of V that sum to w. Only two prunings, both valid: (1) the set reached is what matters, not the order, so a
    set is expanded once; (2) the deficiency must reach 0: a helper inserted s levels from now has at most
    (current pair count of any vector) + s pairs, because every helper adds at most one pair (h, w + h) to a given w."""

    def __init__(self, D, r, node_cap=5_000_000):
        self.D = list(D)
        self.Dset = set(self.D)
        self.r = r
        self.idx, self.piv, self.pairs = base_data(self.D)
        self.def0 = len(self.D) - r - len(self.piv)
        self.nodes = 0
        self.cap = node_cap
        self.found = None

    def _cands(self, helpers):
        """Every vector w outside V = D u helpers with w = x + y for x, y in V, with its index pairs."""
        hs = set(helpers)
        cand = {w: set(ps) for w, ps in self.pairs.items() if w not in hs}
        V = self.D + helpers
        nd = len(self.D)
        for ih, h in enumerate(helpers):
            hi = nd + ih
            for jx, x in enumerate(V):
                if jx == hi:
                    continue
                y = h ^ x
                if y in self.Dset or y in hs:
                    continue
                cand.setdefault(y, set()).add((min(hi, jx), max(hi, jx)))
        return cand

    def _dfs(self, helpers, piv, dfc, left, seen):
        if dfc == 0:
            self.found = list(helpers)
            return True
        if left == 0:
            return False
        self.nodes += 1
        if self.nodes > self.cap:
            raise TimeoutError
        cand = self._cands(helpers)
        if not cand:
            return False
        # total gain needed: dfc + left; the helper inserted s levels from now has at most (its current pair count) + s
        # pairs, and the helpers are distinct vectors: compare with the `left` largest current counts
        top = sorted((len(ps) for ps in cand.values()), reverse=True)[:left]
        if sum(top) + left * (left - 1) // 2 < dfc + left:
            return False
        new = len(self.D) + len(helpers)
        for w, ps in sorted(cand.items(), key=lambda kv: -len(kv[1])):
            if left == 1 and len(ps) < dfc + 1:
                break
            key = frozenset(helpers + [w])
            if key in seen:
                continue
            seen.add(key)
            p2 = dict(piv)
            gain = 0
            for i, j in ps:
                gain += _ins(p2, (1 << i) | (1 << j) | (1 << new))
            if self._dfs(helpers + [w], p2, dfc + 1 - gain, left - 1, seen):
                return True
        return False

    def count_bound(self):
        """Closed-form lower bound on t_r, valid for every helper set (the dichotomy is not used). Insert the helpers in any
        order; the i-th helper w_i adds at most (#pairs of D summing to w_i) + (i - 1) independent triangles (one pair
        (w_j, w_i + w_j) per earlier helper). def(D) + t must be paid, so
        (sum of the t largest pair counts M_D) + t(t - 1)/2 >= def(D) + t. Returns the least such t."""
        if self.def0 == 0:
            return 0
        ms = sorted((len(ps) for ps in self.pairs.values()), reverse=True)
        t = top = 0
        while True:
            t += 1
            top += ms[t - 1] if t - 1 < len(ms) else 0
            if top + t * (t - 1) // 2 >= self.def0 + t:
                return t

    def _k4(self):
        """Size-4 sets with no helper in D + D, i.e. case (B) at size 4.
        Then every triangle through a helper holds a second helper: {wi, wj, wi + wj} with wi + wj in D (at most 6),
        or {wi, wj, wk} with wi + wj + wk = 0 (at most one such triple, two would force equal helpers, and its three
        pairs then sum to helpers). The rank must rise by def(D) + 4 >= 5, so at least 5 of the 6 pair sums lie in D.
        Take w1 outside the one missing pair: w1 + wj = xj in D for j = 2, 3, 4 and at least two of xi + xj lie in D.
        So W = {u, u + x2, u + x3, u + x4}: enumerate the triples of D and every u (needs r <= 16)."""
        if self.r > 16:
            return "too_large"
        bad = self.Dset | set(self.pairs) | {0}
        for x2, x3, x4 in itertools.combinations(self.D, 3):
            if (x2 ^ x3 in self.Dset) + (x2 ^ x4 in self.Dset) + (x3 ^ x4 in self.Dset) < 2:
                continue
            for u in range(1, 1 << self.r):
                W = [u, u ^ x2, u ^ x3, u ^ x4]
                if any(w in bad for w in W):
                    continue
                if deficiency(self.D + W, self.r) == 0:
                    self.found = W
                    return True
        return False

    def run(self, tmax=3):
        """Returns (t, W): t_r = t exactly when W is not None; (tmax + 1, None) means t_r >= tmax + 1.
        Size 4 (tmax = 4): every smallest set either has a helper in D + D (then W minus it is a smallest set of size
        3 for D u {w}, and case (A) applies again) or is the K4 configuration of _k4."""
        assert tmax <= 4, "proven completeness up to size 4 only"
        if self.def0 == 0:
            return 0, []
        for t in range(1, tmax + 1):
            if self._dfs([], dict(self.piv), self.def0, t, set()):
                return t, self.found
            if t == 4:
                k = self._k4()
                if k == "too_large":
                    return 4, None          # sizes 1-3 refuted only: t_r >= 4
                if k:
                    return 4, self.found
        return tmax + 1, None


class CompleteSearch(RelSearch):
    """Exact t_r for any size, as long as one case never arises (then the result is flagged uncertified).

    Recursion over smallest sets: if W (size s) is a smallest set for V, either some w in W lies in V + V and W - {w}
    is a smallest set (size s - 1) for V u {w}, or no helper lies in V + V ("case B"). In case B every triangle through
    a helper holds a second helper, so the rank can rise by at most C(s, 2) (one triangle per pair of helpers; a
    triple summing to 0 uses up its three pairs), while it must rise by def(V) + s. So case B needs
    def(V) + s <= s(s - 1)/2: impossible for s <= 3, the K4 enumeration for s = 4, not handled for s >= 5 (flag)."""

    def __init__(self, D, r, node_cap=50_000_000):
        super().__init__(D, r, node_cap)
        self.uncertified = 0
        self.k4_runs = 0

    def _k4_at(self, helpers):
        V = self.D + helpers
        Vset = set(V)
        if self.r > 16:
            self.uncertified += 1
            return False
        self.k4_runs += 1
        VV = {x ^ y for x, y in itertools.combinations(V, 2)}
        bad = Vset | VV | {0}
        for x2, x3, x4 in itertools.combinations(V, 3):
            if (x2 ^ x3 in Vset) + (x2 ^ x4 in Vset) + (x3 ^ x4 in Vset) < 2:
                continue
            for u in range(1, 1 << self.r):
                W = [u, u ^ x2, u ^ x3, u ^ x4]
                if any(w in bad for w in W):
                    continue
                if deficiency(V + W, self.r) == 0:
                    self.found = helpers + W
                    return True
        return False

    @staticmethod
    def mantel_rules_out(dfc, s):
        """Case B when V has no triangle at all. The graph G2 on the helpers (edge when two helpers sum to an element of
        V) has no triangle, because one would give three elements of V summing to 0; so it has at most floor(s^2/4)
        edges (Mantel). A zero-sum triple of helpers uses three pairs outside G2 and two triples share no pair. The
        rank can therefore rise by at most e + (C(s, 2) - e)/3 with e = floor(s^2/4), but must rise by def(V) + s."""
        e = s * s // 4
        return e + (s * (s - 1) // 2 - e) // 3 < dfc + s

    def _dfs(self, helpers, piv, dfc, left, seen):
        if dfc == 0:
            self.found = list(helpers)
            return True
        if left == 0:
            return False
        if left >= 4 and dfc + left <= left * (left - 1) // 2:      # case B possible at this node
            # at the root V = D; it has no triangle exactly when the triangle basis of D is empty
            if not helpers and not self.piv and self.mantel_rules_out(dfc, left):
                self.mantel_used = getattr(self, "mantel_used", 0) + 1
            elif left == 4:
                if self._k4_at(helpers):
                    return True
            else:
                self.uncertified += 1
        return super()._dfs(helpers, piv, dfc, left, seen)

    def run_complete(self, tmax):
        """(t, W, certified): least size t <= tmax with a witness W, or (tmax + 1, None, certified)."""
        if self.def0 == 0:
            return 0, [], True
        for t in range(1, tmax + 1):
            if self._dfs([], dict(self.piv), self.def0, t, set()):
                return t, self.found, self.uncertified == 0
        return tmax + 1, None, self.uncertified == 0


def brute_t_rel(D, r, tmax):
    """Reference: every subset of GF(2)^r \\ D of size <= tmax (small r only)."""
    Dset = set(D)
    comp = [v for v in range(1, 1 << r) if v not in Dset]
    for s in range(0, tmax + 1):
        for W in itertools.combinations(comp, s):
            if deficiency(list(D) + list(W), r) == 0:
                return s
    return tmax + 1
