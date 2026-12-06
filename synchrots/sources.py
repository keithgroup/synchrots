"""
Bond-order matrices from sources other than MBS.

The analysis in synchrots.decompose works on any three (N, N) bond-order matrices
with the same atom order. This module supplies readers for the other bond
orders, and a generic file loader:

    pauling_from_xyz(path, ...)          Pauling bond orders from a geometry
                                         (synchrots.pauling)
    wiberg_from_gaussian(text_or_path)   Wiberg bond index matrix (NBO, NAO basis)
                                         from a Gaussian/NBO output
    mayer_from_gaussian(text_or_path)    Mayer bond orders from Gaussian
                                         (Pop=(Full) IOp(6/27=122) prints the block)
    reaxff_from_lammps(path, natoms=None)  LAMMPS `fix reaxff/bonds` file
    load_matrix(path, key=None, index=None)  .npy / .npz / .csv / .txt / .json / .h5
    load_three(R, TS, P, kind=..., **kw)  the three matrices of a reaction

None of these carry a symmetry (σ/π/δ/φ) resolution; that exists only for
MinPop reports. Use synchrots.analyze_matrices(BO_R, BO_TS, BO_P, labels) for the
bonding, antibonding, imbalance and Hammond analysis of any matrices.

Conventions: every reader returns a full symmetric (N, N) array with zero
diagonal, in the file's atom order. Pauling and ReaxFF values are bond orders
already; Wiberg and Mayer too. (MBS condensed populations are the exception
and are doubled by mbs_bond_orders; do not double these.)
"""

import os
import re
import sys

import numpy as np

from .gaussian import read_output

_H_WIBERG = re.compile(r"Wiberg bond index matrix in the NAO basis", re.I)
_H_NBO_SPIN = re.compile(r"\*+\s+(Alpha|Beta)\s+spin orbitals\s+\*+", re.I)
_H_NBO_START = re.compile(r"N A T U R A L\s+A T O M I C\s+O R B I T A L")
_H_MAYER = re.compile(r"^\s*(?:MBS )?Atomic Valencies and Mayer Atomic Bond Orders:")


_H_NBO_HALF = re.compile(r"Computed number of electrons\s+([0-9.]+)\s+does not match "
                         r"expected value of\s+([0-9.]+)")


def _nbo_half_density(lines, hit):
    """
    True when the NBO run that holds line `hit` analyzed half the electrons.

    Gaussian's ROHF on a closed shell hands NBO 3.1 the alpha density only and
    NBO prints 'Computed number of electrons N/2 does not match expected value
    of N'. Populations in that run are half the true ones (so its 'natural
    charges' are Z minus half the population) and Wiberg indices, quadratic in
    the density, are one quarter.
    """
    start = 0
    for k in range(hit, -1, -1):
        if _H_NBO_START.search(lines[k]):
            start = k
            break
    for ln in lines[start:hit + 1]:
        m = _H_NBO_HALF.search(ln)
        if m:
            return abs(2.0 * float(m.group(1)) - float(m.group(2))) < 1e-3
    return False


def _total_density_hits(lines, hits):
    """
    Of the line numbers `hits` inside NBO output, keep those in the
    total-density part of their NBO run.

    For an open shell, NBO prints every block three times: for the total
    density, then under an 'Alpha spin orbitals' banner, then under a 'Beta
    spin orbitals' banner. A block belongs to a spin part when one of those
    banners lies between it and the start of its NBO run. Closed-shell output
    has no banners, so every hit is kept. Falls back to all hits if none
    qualifies.
    """
    keep = []
    for h in hits:
        spin = False
        for k in range(h, -1, -1):
            if _H_NBO_START.search(lines[k]):
                break
            if _H_NBO_SPIN.search(lines[k]):
                spin = True
                break
        if not spin:
            keep.append(h)
    return keep or list(hits)


def _text(text_or_path):
    s = str(text_or_path)
    if "\n" not in s and os.path.exists(s):
        return read_output(s)
    return s


def _zero_diag(M):
    M = np.array(M, dtype=float)
    np.fill_diagonal(M, 0.0)
    return 0.5 * (M + M.T)


# ---------------------------------------------------------------------------
# Pauling (geometry)
# ---------------------------------------------------------------------------
def _find_pauling_module():
    from . import pauling
    return pauling


def pauling_from_xyz(path, bonds=None, scale=1.25, **kw):
    """
    Pauling bond-order matrix n = exp[(D1 - D)/b] from an .xyz file. Returns (matrix with zero diagonal, labels).
    `bonds` (list of (i, j)) fixes the bonded pairs; otherwise they are detected
    from covalent radii scaled by `scale`.
    """
    pb = _find_pauling_module()
    symbols, coords = pb.read_xyz(path)
    M = pb.bond_order_matrix(symbols, coords, bonds=bonds, scale=scale, full=True, **kw)
    labels = [f"{s}{i + 1}" for i, s in enumerate(symbols)]
    return _zero_diag(M), labels


# ---------------------------------------------------------------------------
# Wiberg (NBO, from Gaussian output)
# ---------------------------------------------------------------------------
def wiberg_from_gaussian(text_or_path, occurrence=-1, total=True):
    """
    Wiberg bond index matrix in the NAO basis, as printed by NBO (Gaussian
    `Pop=NBO`). Returns (matrix with zero diagonal, labels) or (None, None).

    An open-shell output holds three matrices per NBO run: total density,
    alpha spin and beta spin. With `total=True` (default) only the
    total-density matrices are counted, and `occurrence` picks among them
    (-1: the last job of the file). `total=False` counts every matrix as
    printed, so occurrence=-1 is then the beta-spin matrix of the last job.

    A closed-shell ROHF job in Gaussian gives NBO the alpha density only (NBO
    prints 'Computed number of electrons N/2 does not match expected value of
    N'). The printed matrix is then one quarter of the total-density one, and
    the matrix returned here is multiplied by 4.

    Format: header line, blank, 'Atom  1  2 ...' column header, dashes, then
    rows ' 1. C   0.0000  1.2345 ...', in blocks of nine columns.
    """
    lines = _text(text_or_path).splitlines()
    hits = [i for i, ln in enumerate(lines) if _H_WIBERG.search(ln)]
    if not hits:
        return None, None
    if total:
        hits = _total_density_hits(lines, hits)
    # closed-shell ROHF in Gaussian: NBO saw the alpha density only, and the
    # Wiberg index is quadratic in the density (see _nbo_half_density)
    factor = 4.0 if _nbo_half_density(lines, hits[occurrence]) else 1.0
    entries, labels, cols, started = {}, {}, [], False
    row_re = re.compile(r"^\s*(\d+)\.\s+([A-Z][a-z]?)\s+(.*)$")
    for ln in lines[hits[occurrence] + 1:]:
        s = ln.strip()
        if not s:
            if started and not cols:
                break
            continue
        if s.startswith("Atom"):
            cols = [int(t) - 1 for t in s.split()[1:]]
            continue
        if s.startswith("----"):
            continue
        m = row_re.match(ln)
        if m and cols:
            r = int(m.group(1)) - 1
            labels[r] = m.group(2)
            vals = [float(v) for v in m.group(3).split()]
            for c, v in zip(cols, vals):
                entries[(r, c)] = v
            started = True
            continue
        if started:
            # a non-row, non-header line after rows: next block header or end
            if re.match(r"^\s*Atom", ln):
                continue
            cols = []
            if not re.match(r"^\s*(\d+)\.", ln):
                break
    if not entries:
        return None, None
    n = max(max(i, j) for i, j in entries) + 1
    M = np.zeros((n, n))
    for (i, j), v in entries.items():
        M[i, j] = factor * v
    lab = [f"{labels.get(i, 'X')}{i + 1}" for i in range(n)]
    return _zero_diag(M), lab


# ---------------------------------------------------------------------------
# Mayer (Gaussian)
# ---------------------------------------------------------------------------
def mayer_from_gaussian(text_or_path, occurrence=-1):
    """
    Mayer bond orders from Gaussian's 'Atomic Valencies and Mayer Atomic Bond
    Orders' block (printed with Pop=(Full) IOp(6/27=122)). The diagonal of that
    block is the atomic valency and is dropped. Returns (matrix, valencies) or
    (None, None).
    """
    from .gaussian import parse_mbs_condensed
    lines = _text(text_or_path).splitlines()
    hits = [i for i, ln in enumerate(lines) if _H_MAYER.search(ln)]
    if not hits:
        return None, None
    sub = "\n".join(lines[hits[occurrence]:hits[occurrence] + 2000])
    fake = re.sub(r"^.*$", " MBS Condensed to atoms (all electrons):", sub, count=1, flags=re.M)
    M = parse_mbs_condensed(fake)
    if M is None:
        return None, None
    return _zero_diag(M), np.diag(M).copy()


# ---------------------------------------------------------------------------
# ReaxFF (LAMMPS fix reaxff/bonds)
# ---------------------------------------------------------------------------
def reaxff_from_lammps(path, natoms=None, frame=-1):
    """
    Bond-order matrix from a LAMMPS `fix reaxff/bonds` (or `reax/c/bonds`) file.
    Each frame lists, per atom: id type nb id_1..id_nb mol bo_1..bo_nb abo nlp q.
    Atom ids are 1-based and may appear in any order; the matrix is indexed by
    id - 1. `frame` selects the timestep block (-1 = last). Returns (matrix with
    zero diagonal, types) where types are the LAMMPS type numbers per atom.
    """
    frames, cur = [], []
    with open(path) as fh:
        for ln in fh:
            if ln.startswith("# Timestep"):
                if cur:
                    frames.append(cur)
                cur = []
            elif ln.startswith("#") or not ln.strip():
                continue
            else:
                cur.append(ln.split())
    if cur:
        frames.append(cur)
    if not frames:
        raise ValueError(f"{path}: no bond data found")
    rows = frames[frame]
    n = natoms or max(int(r[0]) for r in rows)
    M = np.zeros((n, n))
    types = np.zeros(n, dtype=int)
    for r in rows:
        i, typ, nb = int(r[0]) - 1, int(r[1]), int(r[2])
        types[i] = typ
        ids = [int(x) - 1 for x in r[3:3 + nb]]
        bos = [float(x) for x in r[4 + nb:4 + 2 * nb]]
        for j, bo in zip(ids, bos):
            M[i, j] = bo
    return _zero_diag(M), types


# ---------------------------------------------------------------------------
# generic files
# ---------------------------------------------------------------------------
def load_matrix(path, key=None, index=None, delimiter=None):
    """
    Load an (N, N) matrix from .npy, .npz (key), .csv/.txt (numeric, a header
    row and a label column are skipped if present), .json (list of lists or
    {'matrix': ...}), or .h5/.hdf5 (dataset `key`, optional first-axis `index`).
    Diagonal is zeroed and the matrix symmetrized.
    """
    p = str(path)
    ext = os.path.splitext(p)[1].lower()
    if ext == ".npy":
        M = np.load(p)
    elif ext == ".npz":
        z = np.load(p)
        M = z[key or list(z.keys())[0]]
    elif ext in (".csv", ".txt", ".dat"):
        import pandas as pd
        df = pd.read_csv(p, header=None, sep=delimiter or (r"\s+" if ext != ".csv" else ","),
                         engine="python")
        # drop non-numeric header row / label column if present
        if not np.issubdtype(df.dtypes.iloc[0], np.number):
            df = df.iloc[:, 1:]
        df = df.apply(lambda col: __import__("pandas").to_numeric(col, errors="coerce"))
        df = df.dropna(how="all").dropna(axis=1, how="all")
        M = df.to_numpy(dtype=float)
    elif ext == ".json":
        import json
        with open(p) as fh:
            d = json.load(fh)
        M = np.array(d["matrix"] if isinstance(d, dict) else d, dtype=float)
    elif ext in (".h5", ".hdf5"):
        import h5py
        with h5py.File(p, "r") as f:
            if key is None:
                raise ValueError("HDF5 needs `key` (dataset path)")
            ds = f[key]
            M = np.array(ds[index] if index is not None else ds[()], dtype=float)
    else:
        raise ValueError(f"unknown matrix file type: {ext}")
    if M.ndim != 2 or M.shape[0] != M.shape[1]:
        raise ValueError(f"{path}: expected a square matrix, got {M.shape}")
    return _zero_diag(M)


def load_three(path_R, path_TS, path_P, kind="matrix", **kw):
    """
    The three matrices of a reaction from one source kind:
      'matrix'  -> load_matrix          'pauling' -> pauling_from_xyz
      'wiberg'  -> wiberg_from_gaussian 'mayer'   -> mayer_from_gaussian
      'reaxff'  -> reaxff_from_lammps
    Returns (BO_R, BO_TS, BO_P, labels or None).
    """
    readers = {"matrix": lambda p: (load_matrix(p, **kw), None),
               "pauling": lambda p: pauling_from_xyz(p, **kw),
               "wiberg": lambda p: wiberg_from_gaussian(p, **kw),
               "mayer": lambda p: (mayer_from_gaussian(p, **kw)[0], None),
               "reaxff": lambda p: (reaxff_from_lammps(p, **kw)[0], None)}
    if kind not in readers:
        raise ValueError(f"kind must be one of {sorted(readers)}")
    out = [readers[kind](p) for p in (path_R, path_TS, path_P)]
    mats = [m for m, _ in out]
    labels = next((l for _, l in out if l is not None), None)
    shapes = {m.shape[0] for m in mats}
    if len(shapes) != 1:
        raise ValueError(f"atom-count mismatch across R/TS/P: {sorted(shapes)}")
    return mats[0], mats[1], mats[2], labels
