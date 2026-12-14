import numpy as np
import pymatching
import pytest
import sinter

from qecdec.memory import binom_sigma
from qecdec.surgery import zz_merge_experiment
from qecdec.unionfind import UnionFindDecoder
from qecdec.window import SlidingWindowDecoder, WindowPlan


def merge_dem(d, p, basis="Z"):
    c, _ = zz_merge_experiment(d, p, basis=basis)
    return c, c.detector_error_model(decompose_errors=True)


def test_window_partition_covers_all_detectors():
    _, dem = merge_dem(3, 0.005)
    plan = WindowPlan(dem, w=4, c=2)
    assert len(plan.windows) > 1
    first = np.concatenate([wd for wd, _, _ in plan.windows])
    assert set(first.tolist()) == set(range(dem.num_detectors))


def test_zero_syndrome_gives_zero_prediction():
    _, dem = merge_dem(3, 0.005)
    plan = WindowPlan(dem, w=3, c=1)
    assert not plan.decode(np.zeros((5, dem.num_detectors), np.uint8)).any()


@pytest.mark.parametrize("basis", ["Z", "X"])
def test_single_window_agrees_with_full_pymatching(basis):
    _, dem = merge_dem(3, 0.006, basis)
    dets, obs, _ = dem.compile_sampler(seed=3).sample(5000)
    full = pymatching.Matching.from_detector_error_model(dem).decode_batch(dets)
    one = WindowPlan(dem, w=1000, c=1000).decode(dets.astype(np.uint8))
    assert len(WindowPlan(dem, w=1000, c=1000).windows) == 1
    assert (full == one).all(axis=1).mean() > 0.995


@pytest.mark.parametrize("basis", ["Z", "X"])
def test_windows_decode_every_single_fault(basis):
    """Every single fault mechanism (incl. ones crossing window/commit boundaries) is decoded exactly."""
    c, dem = merge_dem(3, 0.006, basis)
    plan = WindowPlan(dem, w=3, c=1)
    rng = np.random.default_rng(0)
    errs = [e for e in dem.flattened() if e.type == "error"]
    for e in rng.choice(len(errs), 200, replace=False):
        one = errs[e]
        s = np.zeros((1, dem.num_detectors), np.uint8)
        o = np.zeros(dem.num_observables, np.uint8)
        for t in one.targets_copy():
            if t.is_relative_detector_id():
                s[0, t.val] ^= 1
            elif t.is_logical_observable_id():
                o[t.val] ^= 1
        assert (plan.decode(s)[0] == o).all(), str(one)


@pytest.fixture(scope="module")
def merge_stats():
    c, _ = zz_merge_experiment(5, 0.005, basis="Z")
    task = sinter.Task(circuit=c, json_metadata={})
    dec = {"w10c5": SlidingWindowDecoder(10, 5), "w2c1": SlidingWindowDecoder(2, 1), "uf": UnionFindDecoder(),
           "w4c2": SlidingWindowDecoder(4, 2), "w4c4": SlidingWindowDecoder(4, 4)}
    st = sinter.collect(num_workers=16, tasks=[task], decoders=["pymatching", *dec],
                        custom_decoders=dec, max_shots=300_000, max_errors=500)
    return {s.decoder: s for s in st}


def _rate(s):
    return s.errors / s.shots, binom_sigma(s.errors, s.shots)


@pytest.mark.slow
def test_large_window_close_to_full(merge_stats):
    (lw, sw), (lf, sf) = _rate(merge_stats["w10c5"]), _rate(merge_stats["pymatching"])
    print(f"full {lf:.4g}+-{sf:.2g}  w10c5 {lw:.4g}+-{sw:.2g}")
    assert lw - 2 * sw < 1.2 * lf + 2 * sf


@pytest.mark.slow
def test_small_window_not_better_than_full(merge_stats):
    (ls, ss), (lf, sf) = _rate(merge_stats["w2c1"]), _rate(merge_stats["pymatching"])
    print(f"w2c1 {ls:.4g}+-{ss:.2g}")
    assert ls + 2 * ss > lf - 2 * sf


@pytest.mark.slow
def test_uf_runs_on_merge_graph(merge_stats):
    (lu, su), (lf, sf) = _rate(merge_stats["uf"]), _rate(merge_stats["pymatching"])
    print(f"uf {lu:.4g}+-{su:.2g}")
    assert lu - 2 * su < 2.0 * lf


@pytest.mark.slow
def test_no_buffer_window_not_better_than_buffered(merge_stats):
    """c = w commits edges right at the window's future edge with no look-ahead."""
    (ln, sn), (lb, sb) = _rate(merge_stats["w4c4"]), _rate(merge_stats["w4c2"])
    print(f"w4c4 {ln:.4g}+-{sn:.2g}  w4c2 {lb:.4g}+-{sb:.2g}")
    assert ln + 2 * sn > lb - 2 * sb
