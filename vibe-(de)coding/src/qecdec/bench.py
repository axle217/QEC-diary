"""Shared helpers: decode timing and stats IO."""
from __future__ import annotations

import time

import numpy as np
import sinter
import stim


def time_decoder(decoder: sinter.Decoder, dem: stim.DetectorErrorModel, shots: int, seed: int = 0):
    """Wall-clock seconds per shot of decode_shots_bit_packed (compile excluded), single thread."""
    dets = dem.compile_sampler(seed=seed).sample(shots, bit_packed=True)[0]
    dec = decoder.compile_decoder_for_dem(dem=dem)
    t0 = time.perf_counter()
    dec.decode_shots_bit_packed(bit_packed_detection_event_data=dets)
    return (time.perf_counter() - t0) / shots


def write_stats(path, stats):
    with open(path, "w") as f:
        print(sinter.CSV_HEADER, file=f)
        for s in stats:
            print(s.to_csv_line(), file=f)


def ler(s: sinter.TaskStats):
    """(rate, low, high) with a 1000x likelihood-ratio interval (~3.7 sigma) from sinter."""
    fit = sinter.fit_binomial(num_shots=s.shots, num_hits=s.errors, max_likelihood_factor=1000)
    return fit.best, fit.low, fit.high
