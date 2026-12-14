"""Mutation checks: deliberately break the merge circuit and confirm the acceptance checks catch it.

If one of these starts failing, the corresponding check in test_m3_surgery.py has become too weak.
"""
import numpy as np
import pytest
import stim

from qecdec import surgery
from qecdec.surgery import zz_merge_experiment


def test_mutant_split_without_seam_terms_is_caught(monkeypatch):
    monkeypatch.setattr(surgery, "_split_seam_terms", lambda seam_mx, seam, merged_x: [])
    c, _ = zz_merge_experiment(3, 0.001, basis="Z")
    with pytest.raises(ValueError, match="(?i)non-deterministic|anticommut"):
        c.detector_error_model(decompose_errors=True)


def test_mutant_swapped_cnot_orders_is_caught(monkeypatch):
    monkeypatch.setattr(surgery, "X_ORDER", surgery.Z_ORDER.copy())
    monkeypatch.setattr(surgery, "Z_ORDER", [(1, 1), (1, 0), (0, 1), (0, 0)])
    killed = False
    for basis in ("Z", "X"):
        c, _ = zz_merge_experiment(5, 0.001, basis=basis)
        try:
            killed |= len(c.shortest_graphlike_error()) < 5  # hooks aligned with a logical
        except ValueError:
            killed = True  # schedule no longer measures commuting checks consistently
    assert killed


@pytest.mark.parametrize("drop", [0, -1])
def test_mutant_partial_zz_observable_is_caught(drop):
    c, info = zz_merge_experiment(3, 0.0, basis="Z", flip_b=True)
    m = c.compile_sampler(seed=2).sample(2000)
    full = np.bitwise_xor.reduce(m[:, info.zz_meas], axis=1)
    part = np.bitwise_xor.reduce(m[:, np.delete(np.array(info.zz_meas), drop)], axis=1)
    assert full.all()  # true observable: deterministic ZZ = 1
    assert 0.3 < part.mean() < 0.7  # a single seam check missing -> random, detected by the determinism test
