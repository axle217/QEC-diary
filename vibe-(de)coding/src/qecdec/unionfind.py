"""M2: weighted union-find decoder (Delfosse-Nickerson + Huang-Newman-Brown weighted growth).

Operates on a graphlike stim DetectorErrorModel. Decomposed hyperedges (`A ^ B`) are split
into their graphlike components, each treated as an independent edge carrying the error
probability (the standard approximation used by matching decoders).
"""
from __future__ import annotations

import math
from collections import deque

import numpy as np
import sinter
import stim

EPS = 1e-9


class DecodingGraph:
    """Edges (u, v, weight, obs_mask); v == boundary for boundary edges."""

    def __init__(self, num_detectors: int, num_observables: int):
        self.n = num_detectors
        self.boundary = num_detectors
        self.num_observables = num_observables
        self._edges: dict[tuple[int, int], list] = {}  # (u, v) -> [p, obs_mask]

    def add_edge(self, u: int, v: int | None, p: float, obs_mask: int = 0) -> None:
        if v is None:
            v = self.boundary
        if u == v:
            return
        key = (min(u, v), max(u, v))
        if key in self._edges:
            q, m = self._edges[key]
            if m != obs_mask and p > q:  # observable conflict: keep the likelier mechanism's mask
                m = obs_mask
            self._edges[key] = [q * (1 - p) + p * (1 - q), m]
        else:
            self._edges[key] = [p, obs_mask]

    def finalize(self) -> "DecodingGraph":
        keys = list(self._edges)
        self.eu = [k[0] for k in keys]
        self.ev = [k[1] for k in keys]
        self.eobs = [self._edges[k][1] for k in keys]
        self.ew = [max(math.log((1 - min(p, 0.5 - 1e-12)) / p), EPS * 10) if p > 0 else 1e9
                   for p, _ in (self._edges[k] for k in keys)]
        self.adj: list[list[tuple[int, int]]] = [[] for _ in range(self.n + 1)]
        for e, (u, v) in enumerate(keys):
            self.adj[u].append((v, e))
            self.adj[v].append((u, e))
        return self

    @staticmethod
    def from_dem(dem: stim.DetectorErrorModel) -> "DecodingGraph":
        g = DecodingGraph(dem.num_detectors, dem.num_observables)
        for inst in dem.flattened():
            if inst.type != "error":
                continue
            p = inst.args_copy()[0]
            if p <= 0:
                continue
            dets, obs = [], 0
            for t in inst.targets_copy() + [stim.DemTarget.separator()]:
                if t.is_separator():
                    if len(dets) > 2:
                        raise ValueError(f"non-graphlike error component: {inst}")
                    if dets:
                        g.add_edge(dets[0], dets[1] if len(dets) == 2 else None, p, obs)
                    dets, obs = [], 0
                elif t.is_relative_detector_id():
                    dets.append(t.val)
                elif t.is_logical_observable_id():
                    obs ^= 1 << t.val
        return g.finalize()


class UnionFind:
    def __init__(self, graph: DecodingGraph):
        self.g = graph

    def decode_to_edges(self, defects) -> list[int]:
        """Return edge ids of the correction for a list of fired detectors."""
        g = self.g
        B = g.boundary
        adj, ew, eu, ev = g.adj, g.ew, g.eu, g.ev
        parent: dict[int, int] = {}
        parity: dict[int, int] = {}
        has_b: dict[int, bool] = {}
        frontier: dict[int, list[int]] = {}
        size: dict[int, int] = {}

        def make(v, par):
            parent[v] = v
            parity[v] = par
            has_b[v] = v == B
            frontier[v] = [] if v == B else [v]
            size[v] = 1

        def find(v):
            r = v
            while parent[r] != r:
                r = parent[r]
            while parent[v] != r:
                parent[v], v = r, parent[v]
            return r

        def union(a, b):
            a, b = find(a), find(b)
            if a == b:
                return
            if size[a] < size[b]:
                a, b = b, a
            parent[b] = a
            size[a] += size[b]
            parity[a] ^= parity[b]
            has_b[a] = has_b[a] or has_b[b]
            frontier[a].extend(frontier.pop(b))

        for v in defects:
            make(v, 1)
        if B not in parent:
            make(B, 0)
        growth: dict[int, float] = {}
        grown: list[int] = []

        while True:
            active = [r for r in frontier if parity[r] and not has_b[r]]
            if not active:
                break
            rate: dict[int, int] = {}
            for r in active:
                keep = []
                for v in frontier[r]:
                    live = False
                    for u, e in adj[v]:
                        if growth.get(e, 0.0) >= ew[e]:
                            continue
                        if u in parent and find(u) == r:
                            continue
                        live = True
                        rate[e] = rate.get(e, 0) + 1
                    if live:
                        keep.append(v)
                frontier[r] = keep
            dt = min((ew[e] - growth.get(e, 0.0)) / k for e, k in rate.items())
            newly = []
            for e, k in rate.items():
                x = growth.get(e, 0.0) + k * dt
                if x >= ew[e] - EPS:
                    x = ew[e]
                    newly.append(e)
                growth[e] = x
            for e in newly:
                u, v = eu[e], ev[e]
                if u not in parent:
                    make(u, 0)
                if v not in parent:
                    make(v, 0)
                if find(u) != find(v):
                    union(u, v)
                grown.append(e)
        return self._peel(grown, set(defects))

    def _peel(self, grown: list[int], defects: set[int]) -> list[int]:
        g = self.g
        B = g.boundary
        sub: dict[int, list[tuple[int, int]]] = {}
        for e in grown:
            u, v = g.eu[e], g.ev[e]
            sub.setdefault(u, []).append((v, e))
            sub.setdefault(v, []).append((u, e))
        seen: set[int] = set()
        order: list[int] = []
        pedge: dict[int, int] = {}
        pvert: dict[int, int] = {}
        roots = ([B] if B in sub else []) + list(sub)
        for root in roots:
            if root in seen:
                continue
            seen.add(root)
            q = deque([root])
            while q:
                x = q.popleft()
                order.append(x)
                for y, e in sub[x]:
                    if y not in seen:
                        seen.add(y)
                        pedge[y], pvert[y] = e, x
                        q.append(y)
        d = {v: 1 for v in defects}
        corr = []
        for x in reversed(order):
            if d.get(x) and x in pedge:
                corr.append(pedge[x])
                d[x] = 0
                p = pvert[x]
                d[p] = d.get(p, 0) ^ 1
        return corr

    def decode(self, defects) -> int:
        """Observable flip bitmask predicted for the given fired detectors."""
        m = 0
        for e in self.decode_to_edges(defects):
            m ^= self.g.eobs[e]
        return m


class CompiledUnionFind(sinter.CompiledDecoder):
    def __init__(self, dem: stim.DetectorErrorModel):
        self.uf = UnionFind(DecodingGraph.from_dem(dem))
        self.nd = dem.num_detectors
        self.no = dem.num_observables

    def decode_shots_bit_packed(self, *, bit_packed_detection_event_data: np.ndarray) -> np.ndarray:
        dets = np.unpackbits(bit_packed_detection_event_data, axis=1, bitorder="little")[:, : self.nd]
        nb = (self.no + 7) // 8
        out = np.zeros((dets.shape[0], nb), dtype=np.uint8)
        for i, row in enumerate(dets):
            idx = np.flatnonzero(row)
            if idx.size:
                m = self.uf.decode(idx.tolist())
                out[i] = np.frombuffer(m.to_bytes(nb, "little"), dtype=np.uint8)
        return out


class UnionFindDecoder(sinter.Decoder):
    def compile_decoder_for_dem(self, *, dem: stim.DetectorErrorModel) -> sinter.CompiledDecoder:
        return CompiledUnionFind(dem)
