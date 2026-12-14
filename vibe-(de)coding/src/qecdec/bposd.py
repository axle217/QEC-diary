"""BP+OSD (ldpc) as a sinter decoder with compile_decoder_for_dem (for uniform timing).

Each DEM error mechanism (whole, ignoring `^` decomposition) is one column; identical columns
are merged (independent XOR of probabilities). Default BP is product-sum: min-sum (scale 0.625)
converged to wrong weight-5 codewords on ~0.7% of single faults of the d=3 merge DEM.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import sinter
import stim
from ldpc import BpOsdDecoder


def dem_to_matrices(dem: stim.DetectorErrorModel):
    cols: dict[tuple, list] = {}
    for inst in dem.flattened():
        if inst.type != "error":
            continue
        p = inst.args_copy()[0]
        dets, obs = set(), set()
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                dets ^= {t.val}
            elif t.is_logical_observable_id():
                obs ^= {t.val}
        key = (tuple(sorted(dets)), tuple(sorted(obs)))
        q = cols.get(key, 0.0)
        cols[key] = q * (1 - p) + p * (1 - q)
    keys = list(cols)
    H = sp.lil_matrix((dem.num_detectors, len(keys)), dtype=np.uint8)
    L = sp.lil_matrix((dem.num_observables, len(keys)), dtype=np.uint8)
    for j, (dets, obs) in enumerate(keys):
        for i in dets:
            H[i, j] = 1
        for i in obs:
            L[i, j] = 1
    return H.tocsc(), L.tocsr(), np.array([cols[k] for k in keys])


class CompiledBpOsd(sinter.CompiledDecoder):
    def __init__(self, dem, **kw):
        H, self.L, pri = dem_to_matrices(dem)
        self.nd, self.no = dem.num_detectors, dem.num_observables
        self.dec = BpOsdDecoder(H, error_channel=list(pri), **kw)

    def decode_shots_bit_packed(self, *, bit_packed_detection_event_data: np.ndarray) -> np.ndarray:
        dets = np.unpackbits(bit_packed_detection_event_data, axis=1, bitorder="little")[:, : self.nd]
        out = np.zeros((dets.shape[0], self.no), dtype=np.uint8)
        for i, row in enumerate(dets):
            if row.any():
                out[i] = (self.L @ self.dec.decode(row)) % 2
        return np.packbits(out, axis=1, bitorder="little")


class BpOsdSinterDecoder(sinter.Decoder):
    def __init__(self, max_iter=30, bp_method="product_sum", ms_scaling_factor=0.625,
                 osd_method="osd_cs", osd_order=7):
        self.kw = dict(max_iter=max_iter, bp_method=bp_method, ms_scaling_factor=ms_scaling_factor,
                       osd_method=osd_method, osd_order=osd_order)

    def compile_decoder_for_dem(self, *, dem: stim.DetectorErrorModel) -> sinter.CompiledDecoder:
        return CompiledBpOsd(dem, **self.kw)
