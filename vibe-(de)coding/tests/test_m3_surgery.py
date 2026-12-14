import numpy as np
import pytest
import sinter
import stim

from qecdec.memory import binom_sigma, memory_circuit
from qecdec.surgery import memory_experiment, region_stabilizers, zz_merge_experiment


def pauli(stab_support, basis, qubits):
    s = "".join(basis if q in stab_support else "_" for q in qubits)
    return stim.PauliString(s)


@pytest.mark.parametrize("d", [3, 5])
def test_patch_stabilizers_form_code_with_one_logical(d):
    qubits = [(x, y) for x in range(d) for y in range(d)]
    st = [pauli(s.support, s.basis, qubits) for s in region_stabilizers(0, d - 1, 0, d - 1)]
    assert len(st) == d * d - 1
    assert all(a.commutes(b) for a in st for b in st)
    zl = pauli({(0, y) for y in range(d)}, "Z", qubits)
    xl = pauli({(x, 0) for x in range(d)}, "X", qubits)
    assert all(zl.commutes(s) and xl.commutes(s) for s in st)
    assert not zl.commutes(xl)
    # independence: the stabilizers fit in a valid tableau (raises if dependent / anticommuting)
    stim.Tableau.from_stabilizers(st + [zl])


@pytest.mark.parametrize("d", [3, 5])
@pytest.mark.parametrize("basis", ["Z", "X"])
def test_own_memory_matches_stim_distance(d, basis):
    c = memory_experiment(d, 0.001, basis=basis)
    assert len(c.shortest_graphlike_error()) == d
    det = c.without_noise().compile_detector_sampler().sample(100)
    assert not det.any()


@pytest.mark.slow
def test_own_memory_ler_matches_stim_generated():
    tasks = [sinter.Task(circuit=memory_experiment(3, 0.006), json_metadata={"g": "own"}),
             sinter.Task(circuit=memory_circuit(3, 0.006), json_metadata={"g": "stim"})]
    st = {s.json_metadata["g"]: s for s in sinter.collect(
        num_workers=16, tasks=tasks, decoders=["pymatching"], max_shots=1_000_000, max_errors=2000)}
    a, b = st["own"], st["stim"]
    la, lb = a.errors / a.shots, b.errors / b.shots
    z = (la - lb) / (binom_sigma(a.errors, a.shots) ** 2 + binom_sigma(b.errors, b.shots) ** 2) ** 0.5
    assert abs(z) < 4, (la, lb)


def raw(circuit, shots=2000):
    m = circuit.compile_sampler(seed=1).sample(shots)
    conv = circuit.compile_m2d_converter(skip_reference_sample=True)
    det, obs = conv.convert(measurements=m, separate_observables=True)
    return m, det, obs


@pytest.mark.parametrize("d", [3, 5])
@pytest.mark.parametrize("flip_b", [False, True])
def test_merge_noiseless_z_basis(d, flip_b):
    c, info = zz_merge_experiment(d, 0.0, basis="Z", flip_b=flip_b)
    assert info.observables == ["ZZ_merge", "Z_A", "Z_B"]
    m, det, obs = raw(c)
    assert not det.any()  # every detector has deterministic, even parity
    expect = np.array([flip_b, False, flip_b])
    assert (obs == expect).all()


@pytest.mark.parametrize("d", [3, 5])
def test_merge_noiseless_x_basis(d):
    c, info = zz_merge_experiment(d, 0.0, basis="X")
    m, det, obs = raw(c)
    assert not det.any()
    assert not obs.any()  # X_A X_B preserved through merge + split
    zz = np.bitwise_xor.reduce(m[:, info.zz_meas], axis=1)
    assert 0.4 < zz.mean() < 0.6  # Z_A Z_B on |++> is a genuinely random measurement


@pytest.mark.parametrize("d", [3, 5])
@pytest.mark.parametrize("basis", ["Z", "X"])
def test_merge_noisy_dem_and_distance(d, basis):
    c, _ = zz_merge_experiment(d, 0.001, basis=basis)
    dem = c.detector_error_model(decompose_errors=True)  # raises on non-deterministic detectors
    assert dem.num_detectors > 0
    assert len(c.shortest_graphlike_error()) == d
