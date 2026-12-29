"""Symplecticity diagnostics for the 6D canonical particle map."""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

from .io import read_state_jacobian


def omega6() -> list[list[float]]:
    O = [[0.0] * 6 for _ in range(6)]
    for i in range(3):
        O[i][3 + i] = 1.0
        O[3 + i][i] = -1.0
    return O


OMEGA = omega6()


def omega(dimension: int) -> list[list[float]]:
    """Canonical symplectic form for a phase-space matrix.

    The single-particle case is the usual 6x6 form.  A coupled N-body matrix
    has dimension ``6*N`` and ordering ``(r_1,p_1,r_2,p_2,...)``; its symplectic
    form is the direct sum of N single-particle 6x6 forms.  For non-multiples
    of six the function falls back to the standard ``(q...,p...)`` ordering.
    """
    if dimension % 2:
        raise ValueError("symplectic dimension must be even")
    if dimension % 6 == 0:
        O = [[0.0] * dimension for _ in range(dimension)]
        J = omega6()
        for particle in range(dimension // 6):
            base = 6 * particle
            for i in range(6):
                for j in range(6):
                    O[base + i][base + j] = J[i][j]
        return O
    n = dimension // 2
    O = [[0.0] * dimension for _ in range(dimension)]
    for i in range(n):
        O[i][n + i] = 1.0
        O[n + i][i] = -1.0
    return O


def matmul(A, B):
    n = len(A)
    m = len(B[0])
    k = len(B)
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)]
            for i in range(n)]


def transpose(A):
    return [list(r) for r in zip(*A)]


def frobenius(A) -> float:
    return math.sqrt(sum(x * x for row in A for x in row))


def maxabs(A) -> float:
    return max(abs(x) for row in A for x in row)


def determinant(A) -> float:
    n = len(A)
    M = [row[:] for row in A]
    det = 1.0
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) < 1e-300:
            return 0.0
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            det = -det
        p = M[col][col]
        det *= p
        for r in range(col + 1, n):
            fac = M[r][col] / p
            for c in range(col, n):
                M[r][c] -= fac * M[col][c]
    return det


def metrics_for_matrix(M: Sequence[Sequence[float]]) -> dict:
    Mt = transpose(M)
    n = len(M)
    O = omega(n)
    E = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            E[i][j] = sum(Mt[i][k] * sum(O[k][l] * M[l][j]
                                          for l in range(n))
                          for k in range(n)) - O[i][j]
    om_norm = frobenius(O)
    f = frobenius(E)
    return {
        "max_abs": maxabs(E),
        "frobenius": f,
        "relative": f / om_norm if om_norm else 0.0,
        "det": determinant(M),
        "matrix": M,
    }


@dataclass
class SymplecticReport:
    ok: bool
    tolerance: float
    npar: int
    T: float | None
    max_abs: float
    relative: float
    det_min: float
    det_max: float
    per_particle: list[dict]
    dimension: int = 6
    # Diagnostics from the gauge quadrature inside the transport.  A residual
    # that is limited by the gauge quadrature is not a property of the
    # transport, so surface it instead of silently failing the gate.
    quadrature_ok: bool = True
    warnings: list[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        return {
            "ok": self.ok,
            "tolerance": self.tolerance,
            "npar": self.npar,
            "T": self.T,
            "max_abs": self.max_abs,
            "relative": self.relative,
            "det_min": self.det_min,
            "det_max": self.det_max,
            "dimension": self.dimension,
            "quadrature_ok": self.quadrature_ok,
            "warnings": list(self.warnings),
            "per_particle": [
                {k: v for k, v in d.items() if k != "matrix"}
                for d in self.per_particle
            ],
        }


def check_matrices(matrices: Sequence[Sequence[Sequence[float]]],
                   *, T: float | None = None, tol: float = 1e-5) -> SymplecticReport:
    """Check one or more canonical transport matrices.

    For an uncoupled ensemble the matrices are the individual 6x6 maps.  A
    coupled N-body space-charge run stores one ``(6N)x(6N)`` matrix; in that
    case pass it as the single-element list.  The matrix ordering is
    ``(r_1,p_1,r_2,p_2,...)``.
    """
    per = []
    dims = set()
    for i, M in enumerate(matrices):
        d = metrics_for_matrix(M)
        dims.add(len(M))
        d["particle"] = i
        d["ok"] = d["relative"] <= tol
        per.append(d)
    if not per:
        raise ValueError("no transport matrices to check")
    if len(dims) != 1:
        raise ValueError("all transport matrices must have the same dimension")
    rel = max(d["relative"] for d in per)
    return SymplecticReport(
        ok=all(d["ok"] for d in per),
        tolerance=tol,
        npar=len(per),
        T=T,
        max_abs=max(d["max_abs"] for d in per),
        relative=rel,
        det_min=min(d["det"] for d in per),
        det_max=max(d["det"] for d in per),
        per_particle=per,
        dimension=dims.pop(),
    )


def check_jacobian_file(path: str | Path, *, tol: float = 1e-5) -> SymplecticReport:
    data = read_state_jacobian(path)
    if data.get("coupled"):
        return check_matrices([data["global_matrix"]], T=data["T"], tol=tol)
    return check_matrices(data["matrices"], T=data["T"], tol=tol)


def _solve_linear(A, b):
    n = len(A)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) < 1e-300:
            raise ValueError("singular least-squares normal matrix")
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        p = M[col][col]
        for c in range(col, n + 1):
            M[col][c] /= p
        for r in range(n):
            if r == col:
                continue
            fac = M[r][col]
            if fac == 0.0:
                continue
            for c in range(col, n + 1):
                M[r][c] -= fac * M[col][c]
    return [M[i][n] for i in range(n)]


def fit_linear_map(z0: Sequence[Sequence[float]],
                   z1: Sequence[Sequence[float]]) -> list[list[float]]:
    """Least-squares affine map z1 ~= M z0 + b for an ensemble."""
    if len(z0) != len(z1):
        raise ValueError("initial and final ensembles must have equal length")
    if len(z0) < 7:
        raise ValueError("need at least 7 particles to fit a 6D affine map")
    N = len(z0)
    X = [[0.0] * 7 for _ in range(N)]
    for i, row in enumerate(z0):
        if len(row) != 6:
            raise ValueError("each phase-space row must have six components")
        X[i][:6] = [float(v) for v in row]
        X[i][6] = 1.0
    # Normal equations X^T X and X^T z1
    XtX = [[sum(X[k][i] * X[k][j] for k in range(N)) for j in range(7)]
           for i in range(7)]
    M = [[0.0] * 6 for _ in range(6)]
    for c in range(6):
        Xty = [sum(X[k][i] * z1[k][c] for k in range(N)) for i in range(7)]
        beta = _solve_linear(XtX, Xty)
        for r in range(6):
            M[c][r] = beta[r]
    return M


def check_from_arrays(z0: Sequence[Sequence[float]],
                      z1: Sequence[Sequence[float]],
                      *, tol: float = 1e-5) -> SymplecticReport:
    """Check an affine map fitted to initial/final ensembles.

    This is the standalone fallback for arbitrary GPT runs; it does not need
    the AD element.  It is most reliable for a small linear beam and for
    ensembles spanning the six phase-space directions.
    """
    M = fit_linear_map(z0, z1)
    return check_matrices([M], tol=tol)


def check_gdf_time_slices(gdf_path: str | Path,
                          t_initial: float | None = None,
                          t_final: float | None = None,
                          *, tol: float = 1e-5) -> SymplecticReport:
    """Mechanical-map check for a GPT run with at least two ``tout`` slices.

    Requires ``easygdf`` (and numpy).  GDF stores beta (Bx/By/Bz) and gamma
    (G); this function reconstructs gamma*beta.  That is the *mechanical*
    momentum.  It is canonical only when the vector potential is zero
    (electric-only systems, or a gauge with A=0 in the sampled region).  In a
    magnetic field use the tangent-based canonical checker, or canonicalize
    the states externally and call ``check_from_arrays``.  The map is fitted
    by least squares from the particle ensemble; use a small, approximately
    linear beam for a meaningful diagnosis.  No AD element or custom GPT
    executable is needed.
    """
    try:
        import easygdf  # type: ignore
    except ImportError as exc:  # pragma: no cover - optional dependency
        raise RuntimeError(
            "check_gdf_time_slices requires easygdf; install it in the "
            "analysis environment or use the tangent-based check") from exc
    d = easygdf.load_screens_touts(str(gdf_path))
    groups = d.get("touts", [])
    if len(groups) < 2:
        raise ValueError(f"{gdf_path}: need at least two tout time slices")
    times = []
    for g in groups:
        t = g.get("time")
        if t is None:
            raise ValueError(f"{gdf_path}: tout group has no time coordinate")
        try:
            times.append(float(list(t.ravel())[0]))
        except Exception:
            times.append(float(t))
    def pick(t):
        return min(range(len(times)), key=lambda i: abs(times[i] - t))
    i0 = pick(t_initial) if t_initial is not None else 0
    i1 = pick(t_final) if t_final is not None else len(groups) - 1
    if i0 == i1:
        raise ValueError("initial and final times select the same group")
    def states(g):
        x = list(g["x"]); y = list(g["y"]); z = list(g["z"])
        # GDF stores beta = gamma*beta (Bx/By/Bz) plus gamma G; some writers
        # store GBx/GBy/GBz = gamma*beta directly.  The canonical state uses
        # gamma*beta, so multiply beta by gamma when only B* is present.
        if all(k in g for k in ("GBx", "GBy", "GBz")):
            px = list(g["GBx"]); py = list(g["GBy"]); pz = list(g["GBz"])
        else:
            bx = list(g["Bx"]); by = list(g["By"]); bz = list(g["Bz"])
            if "G" in g:
                gamma = list(g["G"])
            else:
                gamma = [1.0 / math.sqrt(max(1.0 - (bx[i]*bx[i] + by[i]*by[i] +
                                                  bz[i]*bz[i]), 1e-300))
                         for i in range(len(bx))]
            px = [gamma[i] * bx[i] for i in range(len(bx))]
            py = [gamma[i] * by[i] for i in range(len(by))]
            pz = [gamma[i] * bz[i] for i in range(len(bz))]
        return [[float(x[i]), float(y[i]), float(z[i]),
                 float(px[i]), float(py[i]), float(pz[i])]
                for i in range(len(x))]
    z0 = states(groups[i0]); z1 = states(groups[i1])
    if len(z0) != len(z1):
        raise ValueError("initial and final groups have different particle counts")
    return check_from_arrays(z0, z1, tol=tol)
