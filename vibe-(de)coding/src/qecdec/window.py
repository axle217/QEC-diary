"""M4: sliding-window (in time) matching decoder.

Window k covers detector times [s, s+w) with s = k*c. Edges with an endpoint in the committed
past (t < s) are dropped; edges leaving the window into the future (t >= s+w) become boundary
edges. After matching, edges whose earliest endpoint lies in the commit region [s, s+c) are
committed: their observables are applied and their endpoints at t >= s+c are toggled
(artificial defects) for the next window. The last window commits everything.

Batched trick: each committed edge carries PyMatching fault ids = its observable bits plus one
bit per future endpoint, so `decode_batch` directly returns (observable flips, defect toggles).
"""
from __future__ import annotations

import numpy as np
import pymatching
import sinter
import stim

from qecdec.unionfind import DecodingGraph


class WindowPlan:
    def __init__(self, dem: stim.DetectorErrorModel, w: int, c: int):
        assert 1 <= c <= w
        self.nd, self.no = dem.num_detectors, dem.num_observables
        g = DecodingGraph.from_dem(dem)
        coords = dem.get_detector_coordinates()
        t = np.array([coords[i][-1] for i in range(self.nd)], dtype=float)
        T = int(t.max()) + 1
        tb = lambda v: np.inf if v == g.boundary else t[v]
        self.windows = []
        s = 0
        while True:
            last = s + w >= T
            hi, commit_hi = (np.inf, np.inf) if last else (s + w, s + c)
            dets = np.flatnonzero((t >= s) & (t < hi))
            local = {int(v): i for i, v in enumerate(dets)}
            m = pymatching.Matching()
            art = []  # global detector index for each artificial fault bit
            art_idx = {}
            for e in range(len(g.eu)):
                u, v = g.eu[e], g.ev[e]
                tu, tv = tb(u), tb(v)
                if min(tu, tv) < s or min(tu, tv) >= hi:
                    continue
                fids = set()
                if min(tu, tv) < commit_hi:
                    fids = {k for k in range(self.no) if g.eobs[e] >> k & 1}
                    for x, tx in ((u, tu), (v, tv)):
                        if x != g.boundary and tx >= commit_hi:
                            if x not in art_idx:
                                art_idx[x] = len(art)
                                art.append(x)
                            fids.add(self.no + art_idx[x])
                ins = [local[x] for x, tx in ((u, tu), (v, tv)) if x != g.boundary and tx < hi]
                if len(ins) == 2:
                    m.add_edge(ins[0], ins[1], fault_ids=fids, weight=g.ew[e], merge_strategy="smallest-weight")
                else:
                    m.add_boundary_edge(ins[0], fault_ids=fids, weight=g.ew[e], merge_strategy="smallest-weight")
            m.ensure_num_fault_ids(self.no + len(art))
            self.windows.append((dets, m, np.array(art, dtype=np.int64)))
            if last:
                break
            s += c

    def decode(self, dets: np.ndarray) -> np.ndarray:
        """dets: (shots, nd) uint8 -> (shots, no) uint8 predicted observable flips."""
        S = dets.astype(np.uint8, copy=True)
        obs = np.zeros((S.shape[0], self.no), dtype=np.uint8)
        for wd, m, art in self.windows:
            syn = np.zeros((S.shape[0], m.num_detectors), dtype=np.uint8)
            syn[:, : len(wd)] = S[:, wd][:, : m.num_detectors]
            pred = m.decode_batch(syn)
            obs ^= pred[:, : self.no]
            if len(art):
                S[:, art] ^= pred[:, self.no:]
        return obs


class CompiledWindow(sinter.CompiledDecoder):
    def __init__(self, plan: WindowPlan):
        self.plan = plan

    def decode_shots_bit_packed(self, *, bit_packed_detection_event_data: np.ndarray) -> np.ndarray:
        d = np.unpackbits(bit_packed_detection_event_data, axis=1, bitorder="little")[:, : self.plan.nd]
        return np.packbits(self.plan.decode(d), axis=1, bitorder="little")


class SlidingWindowDecoder(sinter.Decoder):
    def __init__(self, w: int, c: int):
        self.w, self.c = w, c

    def compile_decoder_for_dem(self, *, dem: stim.DetectorErrorModel) -> sinter.CompiledDecoder:
        return CompiledWindow(WindowPlan(dem, self.w, self.c))
