"""Readers/writers for the binary files written by the GPT AD element.

The formats are intentionally small and dependency-free so that the analysis
side can be run with the system Python.
"""
from __future__ import annotations

import struct
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

TRAJ_MAGIC = b"GPTADT01"
SEED_MAGIC = b"GPTADS01"
JAC_MAGIC = b"GPTADJ01"


@dataclass
class Trajectory:
    npar: int
    param_names: list[str]
    tstart: list[float]
    q: list[float]
    m: list[float]
    ids: list[int]
    times: list[float]
    alive: list[list[bool]]
    states: list[list[list[float]]]  # [record][particle][x,y,z,GBx,GBy,GBz]

    @property
    def T(self) -> float:
        return self.times[-1] if self.times else 0.0

    resp = 6  # number of phase-space coordinates per particle

    def final(self) -> tuple[list[list[float]], list[bool], float]:
        if not self.times:
            raise ValueError("trajectory contains no records")
        return self.states[-1], self.alive[-1], self.times[-1]


def read_trajectory(path: str | Path, *, final_only: bool = False) -> Trajectory:
    """Read a GPT-AD trajectory.

    ``final_only=True`` validates the header and reads only the last dense
    record.  The adjoint C++ controller still needs every record, but the
    Python driver only needs the terminal state for the seed; avoiding a
    Python list for every frame cuts driver memory and import time
    substantially for long runs.
    """
    data = Path(path).read_bytes()
    if len(data) < 8 or data[:8] != TRAJ_MAGIC:
        raise ValueError(f"{path}: not a GPT AD trajectory file")
    off = 8
    version, npar, nparams, _reserved = struct.unpack_from("<iiii", data, off)
    off += 16
    if version != 1:
        raise ValueError(f"{path}: unsupported trajectory version {version}")
    if npar <= 0 or nparams < 0:
        raise ValueError(f"{path}: invalid particle/parameter count")
    names: list[str] = []
    for _ in range(nparams):
        (n,) = struct.unpack_from("<i", data, off)
        off += 4
        if n < 0 or n > 4096:
            raise ValueError(f"{path}: invalid parameter name length")
        names.append(data[off:off + n].decode("utf-8", errors="replace"))
        off += n
    tstart, q, m, ids = [], [], [], []
    for _ in range(npar):
        ts, qq, mm, pid = struct.unpack_from("<dddI", data, off)
        off += 28
        tstart.append(ts)
        q.append(qq)
        m.append(mm)
        ids.append(pid)
    record_size = 8 + npar * 56
    remaining = len(data) - off
    if remaining < 0 or remaining % record_size != 0:
        raise ValueError(f"{path}: truncated or malformed trajectory records")
    nrec = remaining // record_size
    if nrec == 0:
        raise ValueError(f"{path}: trajectory contains no records")
    if final_only:
        off += (nrec - 1) * record_size
        nrec = 1
    times: list[float] = []
    alive: list[list[bool]] = []
    states: list[list[list[float]]] = []
    for _ in range(nrec):
        (t,) = struct.unpack_from("<d", data, off)
        off += 8
        a_rec: list[bool] = []
        z_rec: list[list[float]] = []
        for _ in range(npar):
            (aflag,) = struct.unpack_from("<d", data, off)
            off += 8
            z = list(struct.unpack_from("<6d", data, off))
            off += 48
            a_rec.append(aflag != 0.0)
            z_rec.append(z)
        times.append(t)
        alive.append(a_rec)
        states.append(z_rec)
    return Trajectory(npar, names, tstart, q, m, ids, times, alive, states)


def read_state_jacobian(path: str | Path) -> dict:
    data = Path(path).read_bytes()
    if len(data) < 8 or data[:8] != JAC_MAGIC:
        raise ValueError(f"{path}: not a GPT AD state-Jacobian file")
    off = 8
    version, npar = struct.unpack_from("<ii", data, off)
    off += 8
    if version == 2:
        ncols, = struct.unpack_from("<i", data, off)
        off += 4
        (T,) = struct.unpack_from("<d", data, off)
        off += 8
        nrows = 6 * npar
        if ncols != nrows:
            raise ValueError(
                f"{path}: coupled Jacobian should be square, got "
                f"{nrows}x{ncols}")
        vals = struct.unpack_from(f"<{nrows * ncols}d", data, off)
        M = [list(vals[r * ncols:(r + 1) * ncols]) for r in range(nrows)]
        if off + 8 * nrows * ncols != len(data):
            raise ValueError(f"{path}: trailing bytes in coupled Jacobian")
        return {"version": 2, "coupled": True, "npar": npar,
                "ncols": ncols, "T": T, "global_matrix": M}
    if version != 1:
        raise ValueError(f"{path}: unsupported Jacobian version {version}")
    (T,) = struct.unpack_from("<d", data, off)
    off += 8
    mats: list[list[list[float]]] = []
    for _ in range(npar):
        M = [list(struct.unpack_from("<6d", data, off + 8 * (c * 6)))
             for c in range(6)]
        off += 36 * 8
        mats.append(M)
    return {"version": 1, "coupled": False, "npar": npar, "ncols": 6,
            "T": T, "matrices": mats}


def write_seed(path: str | Path, grad: Sequence[Sequence[float]]) -> None:
    npar = len(grad)
    if npar == 0:
        raise ValueError("seed matrix is empty")
    with open(path, "wb") as f:
        f.write(SEED_MAGIC)
        f.write(struct.pack("<ii", 1, npar))
        for row in grad:
            if len(row) != 6:
                raise ValueError("each seed row must have six components")
            f.write(struct.pack("<6d", *(float(x) for x in row)))


def read_gradient(path: str | Path) -> dict:
    meta: dict = {"values": {}, "param_names": []}
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) == 2 and parts[0] in {"nparam", "npar", "T"}:
            if parts[0] == "T":
                meta["T"] = float(parts[1])
            else:
                meta[parts[0]] = int(parts[1])
        elif len(parts) >= 2:
            name = parts[0]
            val = float(parts[1])
            meta["param_names"].append(name)
            meta["values"][name] = val
    return meta


def read_base_canonical(path: str | Path) -> dict:
    """Read the canonical-transform K matrices written by ``ad("base",...)``.

    The file stores one 3x3 matrix per base particle, with
    ``K = q/(m c) * dA/dr`` at the final particle positions.
    """
    lines = Path(path).read_text().splitlines()
    npar = None
    T = None
    mats: dict[int, list[list[float]]] = {}
    for raw in lines:
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if parts[0] == "npar":
            npar = int(parts[1])
        elif parts[0] == "T":
            T = float(parts[1])
        else:
            if len(parts) != 10:
                raise ValueError(f"{path}: malformed canonical row")
            idx = int(parts[0])
            vals = [float(x) for x in parts[1:]]
            mats[idx] = [vals[0:3], vals[3:6], vals[6:9]]
    if npar is None or T is None or len(mats) != npar:
        raise ValueError(f"{path}: incomplete canonical-transform file")
    return {"npar": npar, "T": T,
            "matrices": [mats[i] for i in range(npar)]}
