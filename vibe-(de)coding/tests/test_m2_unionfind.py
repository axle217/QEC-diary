import numpy as np
import pytest
import sinter
import stim

from qecdec.memory import binom_sigma, memory_circuit
from qecdec.unionfind import CompiledUnionFind, DecodingGraph, UnionFind, UnionFindDecoder


def uf_from(text):
    return UnionFind(DecodingGraph.from_dem(stim.DetectorErrorModel(text)))


def edges_as_pairs(uf, es):
    g = uf.g
    return sorted((g.eu[e], g.ev[e]) for e in es)


# chain: B -0- D0 -1- D1 -2- D2 -3- B, observable on the left boundary edge
CHAIN = """
error(0.01) D0 L0
error(0.1) D0 D1
error(0.1) D1 D2
error(0.01) D2
"""


def test_dem_parsing_and_hyperedge_split():
    g = DecodingGraph.from_dem(stim.DetectorErrorModel(
        "error(0.1) D0 D1 ^ D2 L0\nerror(0.2) D0 D1\ndetector D3"))
    pairs = {(u, v): (o) for u, v, o in zip(g.eu, g.ev, g.eobs)}
    assert pairs == {(0, 1): 0, (2, 4): 1}
    i = list(pairs).index((0, 1))
    p = 0.1 * 0.8 + 0.2 * 0.9  # parallel edges combine as XOR of independent errors
    assert g.ew[i] == pytest.approx(np.log((1 - p) / p))


def test_non_graphlike_rejected():
    with pytest.raises(ValueError):
        DecodingGraph.from_dem(stim.DetectorErrorModel("error(0.1) D0 D1 D2"))


def test_growth_pairs_adjacent_defects():
    uf = uf_from(CHAIN)
    assert edges_as_pairs(uf, uf.decode_to_edges([1, 2])) == [(1, 2)]
    assert uf.decode([1, 2]) == 0


def test_weighted_growth_prefers_cheap_boundary():
    # single defect at D0: boundary edge (p=0.01, w~4.6) vs path to the right boundary (w~2.2+2.2+4.6)
    uf = uf_from(CHAIN)
    assert edges_as_pairs(uf, uf.decode_to_edges([0])) == [(0, 3)]
    assert uf.decode([0]) == 1


def test_weighted_growth_boundary_beats_long_bulk_edge():
    uf = uf_from("""
    error(0.3) D0
    error(0.001) D0 D1
    error(0.3) D1 L0
    """)
    assert edges_as_pairs(uf, uf.decode_to_edges([0, 1])) == [(0, 2), (1, 2)]
    assert uf.decode([0, 1]) == 1


def test_cluster_merging_three_clusters():
    # defects 0,1,2 on a chain: 0 and 1 merge into an even cluster, which then absorbs odd 2's growth
    uf = uf_from("""
    error(0.001) D0
    error(0.2) D0 D1
    error(0.1) D1 D2
    error(0.001) D2 D3
    error(0.4) D3 L0
    """)
    es = uf.decode_to_edges([0, 1, 2])
    syn = np.zeros(5, int)
    for e in es:
        syn[uf.g.eu[e]] ^= 1
        syn[uf.g.ev[e]] ^= 1
    assert list(syn[:4]) == [1, 1, 1, 0]


def test_peeling_on_cycle_gives_valid_correction():
    uf = uf_from("""
    error(0.1) D0 D1
    error(0.1) D1 D2
    error(0.1) D2 D3
    error(0.1) D3 D0
    error(0.001) D0
    """)
    for defects in ([0, 2], [1, 3], [0, 1, 2, 3]):
        syn = np.zeros(5, int)
        for e in uf.decode_to_edges(defects):
            syn[uf.g.eu[e]] ^= 1
            syn[uf.g.ev[e]] ^= 1
        assert set(np.flatnonzero(syn[:4])) == set(defects)


@pytest.mark.parametrize("d", [3, 5])
def test_correction_reproduces_syndrome_on_surface_code(d):
    dem = memory_circuit(d, 0.01).detector_error_model(decompose_errors=True)
    uf = UnionFind(DecodingGraph.from_dem(dem))
    dets = dem.compile_sampler().sample(300)[0]
    for row in dets:
        defects = np.flatnonzero(row).tolist()
        syn = np.zeros(dem.num_detectors + 1, int)
        for e in uf.decode_to_edges(defects):
            syn[uf.g.eu[e]] ^= 1
            syn[uf.g.ev[e]] ^= 1
        assert set(np.flatnonzero(syn[:-1])) == set(defects)


def test_bit_packed_interface():
    dem = memory_circuit(3, 0.005).detector_error_model(decompose_errors=True)
    dets, obs = dem.compile_sampler().sample(200, bit_packed=True)[:2]
    pred = CompiledUnionFind(dem).decode_shots_bit_packed(bit_packed_detection_event_data=dets)
    assert pred.shape == obs.shape and pred.dtype == np.uint8


@pytest.mark.slow
@pytest.mark.parametrize("d", [3, 5])
def test_ler_close_to_pymatching(d):
    p = 0.005
    task = sinter.Task(circuit=memory_circuit(d, p), json_metadata={"d": d})
    st = sinter.collect(num_workers=16, tasks=[task], decoders=["pymatching", "uf"],
                        custom_decoders={"uf": UnionFindDecoder()},
                        max_shots=200_000, max_errors=400)
    r = {s.decoder: s for s in st}
    uf, pm = r["uf"], r["pymatching"]
    luf, lpm = uf.errors / uf.shots, pm.errors / pm.shots
    sig = (binom_sigma(uf.errors, uf.shots) ** 2 / lpm ** 2
           + binom_sigma(pm.errors, pm.shots) ** 2 * luf ** 2 / lpm ** 4) ** 0.5
    ratio = luf / lpm
    print(f"d={d} p={p} UF/PM = {ratio:.3f} +- {sig:.3f}")
    assert ratio - 2 * sig < 1.6, ratio  # UF within 1.6x of MWPM
    assert ratio + 2 * sig > 0.9, ratio  # and not implausibly better than MWPM


def test_double_rate_growth_between_odd_clusters():
    # bulk edge w=4.0 between two defects, boundary edges w=2.5 each: MWPM pairs them (4 < 5).
    # The shared edge grows from both sides (rate 2) and completes at t=2 < 2.5. With rate-1
    # growth it would complete at t=4 and both defects would wrongly go to the boundary.
    uf = uf_from("""
    error(0.018) D0 D1
    error(0.0759) D0 L0
    error(0.0759) D1
    """)
    assert edges_as_pairs(uf, uf.decode_to_edges([0, 1])) == [(0, 1)]
    assert uf.decode([0, 1]) == 0


def _single_fault_cases(dem):
    for inst in dem.flattened():
        if inst.type != "error":
            continue
        dets, obs = set(), 0
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                dets ^= {t.val}
            elif t.is_logical_observable_id():
                obs ^= 1 << t.val
        yield str(inst), sorted(dets), obs


@pytest.mark.parametrize("which", ["memory3", "memory5", "merge3"])
def test_every_single_fault_decoded_exactly(which):
    from qecdec.surgery import zz_merge_experiment
    c = {"memory3": lambda: memory_circuit(3, 0.005), "memory5": lambda: memory_circuit(5, 0.005),
         "merge3": lambda: zz_merge_experiment(3, 0.005)[0]}[which]()
    dem = c.detector_error_model(decompose_errors=True)
    uf = UnionFind(DecodingGraph.from_dem(dem))
    bad = [name for name, dets, obs in _single_fault_cases(dem) if uf.decode(dets) != obs]
    assert not bad, (len(bad), bad[:3])
