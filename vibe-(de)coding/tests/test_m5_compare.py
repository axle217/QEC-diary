import numpy as np
import sinter

from qecdec.bposd import BpOsdSinterDecoder, dem_to_matrices
from qecdec.memory import memory_circuit
from qecdec.surgery import zz_merge_experiment


def _single_faults(dem, n=150, seed=0):
    errs = [e for e in dem.flattened() if e.type == "error"]
    rng = np.random.default_rng(seed)
    for k in rng.choice(len(errs), min(n, len(errs)), replace=False):
        s = np.zeros(dem.num_detectors, np.uint8)
        o = np.zeros(dem.num_observables, np.uint8)
        for t in errs[k].targets_copy():
            if t.is_relative_detector_id():
                s[t.val] ^= 1
            elif t.is_logical_observable_id():
                o[t.val] ^= 1
        yield s, o


def test_dem_matrices_shapes():
    dem = memory_circuit(3, 0.005).detector_error_model(decompose_errors=True)
    H, L, pri = dem_to_matrices(dem)
    assert H.shape[0] == dem.num_detectors and L.shape[0] == dem.num_observables
    assert H.shape[1] == L.shape[1] == len(pri) and (0 < pri).all() and (pri < 0.5).all()


def test_bposd_decodes_single_faults():
    for c in (memory_circuit(3, 0.005), zz_merge_experiment(3, 0.005)[0]):
        dem = c.detector_error_model(decompose_errors=True)
        dec = BpOsdSinterDecoder().compile_decoder_for_dem(dem=dem)
        for s, o in _single_faults(dem):
            packed = np.packbits(s[None], axis=1, bitorder="little")
            pred = np.unpackbits(dec.decode_shots_bit_packed(bit_packed_detection_event_data=packed),
                                 axis=1, bitorder="little")[0, : dem.num_observables]
            assert (pred == o).all()


def test_correlated_matching_available():
    assert "pymatching-correlated" in sinter.BUILT_IN_DECODERS
