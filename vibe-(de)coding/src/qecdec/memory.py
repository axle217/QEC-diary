"""M1: rotated surface-code memory experiments with circuit-level depolarizing noise."""
from __future__ import annotations

import math
from collections import defaultdict

import numpy as np
import sinter
import stim


def memory_circuit(d: int, p: float, rounds: int | None = None, basis: str = "z") -> stim.Circuit:
    """Uniform circuit-level depolarizing noise of strength p on every location."""
    return stim.Circuit.generated(
        f"surface_code:rotated_memory_{basis}",
        distance=d,
        rounds=rounds if rounds is not None else d,
        after_clifford_depolarization=p,
        before_round_data_depolarization=p,
        before_measure_flip_probability=p,
        after_reset_flip_probability=p,
    )


def memory_tasks(ds, ps, basis: str = "z") -> list[sinter.Task]:
    return [
        sinter.Task(
            circuit=memory_circuit(d, p, basis=basis),
            json_metadata={"d": d, "p": p, "r": d, "b": basis},
        )
        for d in ds
        for p in ps
    ]


def ler_table(stats: list[sinter.TaskStats]) -> dict[int, list[tuple[float, float, int, int]]]:
    """{d: sorted [(p, ler, errors, shots)]}, per-shot logical error rate."""
    out = defaultdict(list)
    for s in stats:
        out[s.json_metadata["d"]].append((s.json_metadata["p"], s.errors / s.shots, s.errors, s.shots))
    return {d: sorted(v) for d, v in out.items()}


def estimate_crossing(table, d1: int, d2: int) -> float | None:
    """p where LER(d1) == LER(d2), by linear interpolation of log(LER2/LER1) in log p."""
    a = {p: l for p, l, _, _ in table[d1]}
    b = {p: l for p, l, _, _ in table[d2]}
    ps = sorted(p for p in a if p in b and a[p] > 0 and b[p] > 0)
    g = [math.log(b[p] / a[p]) for p in ps]
    for i in range(len(ps) - 1):
        if g[i] < 0 <= g[i + 1]:
            x0, x1 = math.log(ps[i]), math.log(ps[i + 1])
            return math.exp(x0 + (x1 - x0) * (-g[i]) / (g[i + 1] - g[i]))
    return None


def binom_sigma(errors: int, shots: int) -> float:
    q = errors / shots
    return math.sqrt(max(q * (1 - q), 1e-300) / shots)


def detectors_deterministic(circuit: stim.Circuit, shots: int = 2000) -> bool:
    det, obs = circuit.without_noise().compile_detector_sampler().sample(shots, separate_observables=True)
    return not det.any() and not obs.any()
