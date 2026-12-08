"""Makes a triangulated two-dimensional complex flag by subdividing edges (used by dunce_exact.py, Section 7.3).

A complex is given by its set of triangles (frozensets of three vertices). It is flag when every 3-cycle of its graph
is a face. As long as there is an empty triangle (a 3-cycle that is not a face), the edge of such a triangle that lies
in the fewest faces is subdivided by a new vertex. Each step keeps the Euler characteristic, the homology and the
property "every edge lies in at least two faces", so a triangulation of the dunce hat stays a triangulation of the
dunce hat, and the graph stays small.
"""
import itertools


def graph_of(tris):
    edges = {frozenset(e) for t in tris for e in itertools.combinations(sorted(t, key=str), 2)}
    adj = {}
    for e in edges:
        a, b = tuple(e)
        adj.setdefault(a, set()).add(b)
        adj.setdefault(b, set()).add(a)
    return edges, adj


def empty_triangles(tris):
    edges, adj = graph_of(tris)
    cyc = set()
    for e in edges:
        a, b = tuple(e)
        for c in adj[a] & adj[b]:
            cyc.add(frozenset([a, b, c]))
    return cyc - set(tris)


def subdivide(tris, u, v, z):
    out = set()
    for t in tris:
        if u in t and v in t:
            (x,) = tuple(t - {u, v})
            out.add(frozenset([u, z, x]))
            out.add(frozenset([z, v, x]))
        else:
            out.add(t)
    return out


def make_flag(tris, max_steps=500):
    k = 0
    while True:
        emp = empty_triangles(tris)
        if not emp:
            return tris, k
        if k >= max_steps:
            raise RuntimeError("flag repair did not finish")
        # subdivide the edge of an empty triangle that lies in the fewest faces (local change)
        best = None
        for c in sorted(emp, key=lambda s: sorted(map(str, s))):
            for u, v in itertools.combinations(sorted(c, key=str), 2):
                nf = sum(1 for t in tris if u in t and v in t)
                if nf and (best is None or nf < best[0]):
                    best = (nf, u, v)
            if best:
                break
        _, u, v = best
        tris = subdivide(tris, u, v, ("s", k))
        k += 1
