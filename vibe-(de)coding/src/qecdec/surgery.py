"""M3: hand-built rotated surface-code circuits and a Z_A Z_B lattice-surgery merge.

Geometry (integer data coordinates (x, y)):
  plaquette (x, y) acts on data {(x,y),(x+1,y),(x,y+1),(x+1,y+1)}; type Z if x+y even else X.
  A region [x0,x1]x[y0,y1] keeps bulk plaquettes, 2-body Z plaquettes on top/bottom edges and
  2-body X plaquettes on left/right edges. Hence Z_L = a column of Z (vertical), X_L = a row of X.

Merge (d odd):  A = [0, d-1], seam column x = d, B = [d+1, 2d]   (all y in [0, d-1]).
  Seam data are prepared in |+>; the new Z plaquettes straddling the seam are random individually,
  their product is Z_A Z_B. X plaquettes touching the seam extend A/B's 2-body X boundary checks
  (deterministic since X_seam = +1). Split = MX on the seam; the 2-body X checks are recovered as
  (last merged 4-body X) * (two seam MX outcomes).
Noise (same model as stim's generated circuits): DEPOLARIZE1(p) on active data before each round,
X/Z flip p after resets, DEPOLARIZE1(p) after H, DEPOLARIZE2(p) after CX, flip p before measurement.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import stim

# CNOT schedule (offsets of data from plaquette lower-left corner). This is stim's generator schedule
# with x and y exchanged: stim's rotated patch is the transpose of ours (its Z_L is a row, ours a column),
# so hook errors stay perpendicular to the logical they could shorten (distance d; see test_mutations.py).
X_ORDER = [(1, 1), (1, 0), (0, 1), (0, 0)]
Z_ORDER = [(1, 1), (0, 1), (1, 0), (0, 0)]


@dataclass(frozen=True)
class Stab:
    x: int
    y: int
    basis: str  # "X" or "Z"
    data: tuple  # 4 slots in schedule order, None where the qubit is absent

    @property
    def support(self):
        return frozenset(q for q in self.data if q is not None)


def region_stabilizers(x0, x1, y0, y1) -> list[Stab]:
    inside = lambda q: x0 <= q[0] <= x1 and y0 <= q[1] <= y1
    out = []
    for x in range(x0 - 1, x1 + 1):
        for y in range(y0 - 1, y1 + 1):
            basis = "Z" if (x + y) % 2 == 0 else "X"
            order = Z_ORDER if basis == "Z" else X_ORDER
            data = tuple((x + dx, y + dy) if inside((x + dx, y + dy)) else None for dx, dy in order)
            n = sum(q is not None for q in data)
            if n == 4:
                out.append(Stab(x, y, basis, data))
            elif n == 2:
                horiz_edge = y in (y0 - 1, y1)
                if (horiz_edge and basis == "Z") or (not horiz_edge and basis == "X"):
                    out.append(Stab(x, y, basis, data))
    return out


class Builder:
    """Emits rounds of syndrome extraction and keeps a measurement-record index."""

    def __init__(self, p: float):
        self.p = p
        self.c = stim.Circuit()
        self.nmeas = 0
        self.qid: dict = {}
        self.round = 0

    def q(self, key):
        """key: ('d', x, y) data or ('a', x, y) ancilla of plaquette (x, y)."""
        if key not in self.qid:
            i = len(self.qid)
            self.qid[key] = i
            kind, x, y = key
            cx, cy = (2 * x, 2 * y) if kind == "d" else (2 * x + 1, 2 * y + 1)
            self.c.append("QUBIT_COORDS", [i], [cx, cy])
        return self.qid[key]

    def dq(self, qs):
        return [self.q(("d",) + tuple(xy)) for xy in qs]

    def reset(self, qs, basis):
        ids = self.dq(qs)
        self.c.append("R" if basis == "Z" else "RX", ids)
        if self.p:
            self.c.append("X_ERROR" if basis == "Z" else "Z_ERROR", ids, self.p)

    def measure(self, qs, basis) -> dict:
        ids = self.dq(qs)
        self.c.append("M" if basis == "Z" else "MX", ids, self.p or None)
        out = {tuple(xy): self.nmeas + k for k, xy in enumerate(qs)}
        self.nmeas += len(ids)
        return out

    def apply_x(self, qs):
        self.c.append("X", self.dq(qs))

    def syndrome_round(self, stabs: list[Stab], data_qubits) -> dict:
        p, c = self.p, self.c
        c.append("TICK")
        if p:
            c.append("DEPOLARIZE1", self.dq(data_qubits), p)
        anc = [self.q(("a", s.x, s.y)) for s in stabs]
        xanc = [self.q(("a", s.x, s.y)) for s in stabs if s.basis == "X"]
        c.append("R", anc)
        if p:
            c.append("X_ERROR", anc, p)
        c.append("TICK")
        c.append("H", xanc)
        if p:
            c.append("DEPOLARIZE1", xanc, p)
        for k in range(4):
            c.append("TICK")
            pairs = []
            for s in stabs:
                dq = s.data[k]
                if dq is None:
                    continue
                a, dd = self.q(("a", s.x, s.y)), self.q(("d",) + dq)
                pairs += [a, dd] if s.basis == "X" else [dd, a]
            c.append("CX", pairs)
            if p:
                c.append("DEPOLARIZE2", pairs, p)
        c.append("TICK")
        c.append("H", xanc)
        if p:
            c.append("DEPOLARIZE1", xanc, p)
        c.append("TICK")
        c.append("M", anc, p or None)
        out = {(s.x, s.y): self.nmeas + k for k, s in enumerate(stabs)}
        self.nmeas += len(anc)
        self.round += 1
        return out

    def detector(self, meas_indices, x, y, t=None):
        t = self.round - 1 if t is None else t
        recs = [stim.target_rec(i - self.nmeas) for i in sorted(meas_indices)]
        self.c.append("DETECTOR", recs, [2 * x + 1, 2 * y + 1, t])

    def observable(self, meas_indices, k):
        recs = [stim.target_rec(i - self.nmeas) for i in sorted(meas_indices)]
        self.c.append("OBSERVABLE_INCLUDE", recs, k)


def _split_seam_terms(seam_mx: dict, seam, merged_x: Stab) -> list:
    """Seam MX records that turn a merged 4-body X check into the restored 2-body one."""
    return [seam_mx[q] for q in seam if q in merged_x.support]


def _data(x0, x1, y0, y1):
    return [(x, y) for x in range(x0, x1 + 1) for y in range(y0, y1 + 1)]


def _round_detectors(b: Builder, stabs, cur, prev, init_basis=None):
    """Compare each stabilizer with its previous value; at the first round only init_basis ones."""
    for s in stabs:
        k = (s.x, s.y)
        if prev is None:
            if s.basis == init_basis:
                b.detector([cur[k]], s.x, s.y)
        elif k in prev:
            b.detector([cur[k], prev[k]], s.x, s.y)


def _final_detectors(b: Builder, stabs, last, final, basis):
    for s in stabs:
        if s.basis == basis:
            b.detector([last[(s.x, s.y)]] + [final[q] for q in s.support], s.x, s.y, t=b.round)


def memory_experiment(d: int, p: float, rounds: int | None = None, basis: str = "Z") -> stim.Circuit:
    """Single-patch memory with this module's generator (validated against stim's)."""
    b = Builder(p)
    stabs = region_stabilizers(0, d - 1, 0, d - 1)
    data = _data(0, d - 1, 0, d - 1)
    b.reset(data, basis)
    prev = None
    for _ in range(rounds or d):
        cur = b.syndrome_round(stabs, data)
        _round_detectors(b, stabs, cur, prev, basis)
        prev = cur
    final = b.measure(data, basis)
    _final_detectors(b, stabs, prev, final, basis)
    logical = [(0, y) for y in range(d)] if basis == "Z" else [(x, 0) for x in range(d)]
    b.observable([final[q] for q in logical], 0)
    return b.c


@dataclass
class SurgeryInfo:
    d: int
    rounds: tuple
    observables: list = field(default_factory=list)  # names, in observable-index order
    obs_meas: list = field(default_factory=list)     # raw measurement indices for each observable
    merge_round_range: tuple = (0, 0)                # [first, last) round index of the merge phase
    zz_meas: list = field(default_factory=list)      # first-merge-round new-Z outcomes (product = Z_A Z_B)


def zz_merge_experiment(d: int, p: float, rounds: int | None = None, basis: str = "Z",
                        flip_b: bool = False) -> tuple[stim.Circuit, SurgeryInfo]:
    """Two d x d patches -> merge (measure Z_A Z_B) -> split, with `rounds` rounds per phase.

    basis="Z": patches start in |0>|0> (|0>|1> if flip_b). Observables: 0 = merge outcome
      (product of new seam Z plaquettes in the first merge round), 1 = Z_A, 2 = Z_B (final readout).
    basis="X": patches start in |+>|+>. Observable 0 = X_A X_B, carried through merge+split
      (final X row of A and B, times the seam MX outcome on that row at the split).
    """
    assert d % 2 == 1 and d >= 3
    r = rounds or d
    b = Builder(p)
    A, B = (0, d - 1), (d + 1, 2 * d)
    Y = (0, d - 1)
    sa, sb = region_stabilizers(*A, *Y), region_stabilizers(*B, *Y)
    sep = sa + sb
    sm = region_stabilizers(A[0], B[1], *Y)
    data_ab = _data(*A, *Y) + _data(*B, *Y)
    seam = [(d, y) for y in range(d)]
    data_m = data_ab + seam
    sep_by = {(s.x, s.y): s for s in sep}
    new_z = [s for s in sm if s.basis == "Z" and (s.x, s.y) not in sep_by]
    changed_x = [s for s in sm if s.basis == "X" and (s.x, s.y) in sep_by and s.support != sep_by[(s.x, s.y)].support]
    info = SurgeryInfo(d=d, rounds=(r, r, r))

    # Phase 1: separate patches.
    b.reset(data_ab, basis)
    if flip_b:
        b.apply_x(_data(*B, *Y))  # X on every data qubit of B: X_L on an odd-weight row, stabilizers even
    prev = None
    for _ in range(r):
        cur = b.syndrome_round(sep, data_ab)
        _round_detectors(b, sep, cur, prev, basis)
        prev = cur

    # Phase 2: merge.
    b.reset(seam, "X")
    m0 = b.round
    first_merge = None
    for i in range(r):
        cur = b.syndrome_round(sm, data_m)
        for s in sm:
            k = (s.x, s.y)
            if i > 0:
                b.detector([cur[k], prev[k]], s.x, s.y)
            elif s in new_z:
                continue  # random: individual outcome of the joint Z_A Z_B measurement
            elif k in prev:
                b.detector([cur[k], prev[k]], s.x, s.y)  # unchanged, or 2-body X -> 4-body X (seam |+>)
        if i == 0:
            first_merge = cur
        prev = cur
    info.merge_round_range = (m0, b.round)

    # Phase 3: split (MX on seam) and separate rounds.
    seam_mx = b.measure(seam, "X")
    for i in range(r):
        cur = b.syndrome_round(sep, data_ab)
        for s in sep:
            k = (s.x, s.y)
            extra = []
            if i == 0 and s.basis == "X" and any(c.x == s.x and c.y == s.y for c in changed_x):
                extra = _split_seam_terms(seam_mx, seam, next(c for c in changed_x if (c.x, c.y) == k))
            b.detector([cur[k], prev[k]] + extra, s.x, s.y)
        prev = cur

    info.zz_meas = [first_merge[(s.x, s.y)] for s in new_z]

    # Final readout.
    final = b.measure(data_ab, basis)
    _final_detectors(b, sep, prev, final, basis)
    if basis == "Z":
        obs = {
            "ZZ_merge": [first_merge[(s.x, s.y)] for s in new_z],
            "Z_A": [final[(A[0], y)] for y in range(d)],
            "Z_B": [final[(B[0], y)] for y in range(d)],
        }
    else:
        obs = {"XX": [final[(x, 0)] for x in [*range(A[0], A[1] + 1), *range(B[0], B[1] + 1)]] + [seam_mx[(d, 0)]]}
    for k, (name, ms) in enumerate(obs.items()):
        b.observable(ms, k)
        info.observables.append(name)
        info.obs_meas.append(ms)
    return b.c, info
