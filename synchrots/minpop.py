"""
Read MinPop (github.com/keithgroup/minpop) reports.

MinPop prints the same "MBS Condensed to atoms (all electrons)" block as
Gaussian, so the total bond orders come through the Gaussian parser unchanged.
With -symmetry it also prints the bond populations resolved by symmetry class,
one block per class (σ, π, δ, φ) for the total density and for the spin
density, in the same matrix format. This module reads those, plus the atom
labels (MinPop prints element symbols in the matrix rows) and the Mulliken
charges and spin populations.

Functions
---------
is_minpop_output(text)                     True for a MinPop report
parse_labels(text)                         ['O1', 'H2', ...] from the matrix rows
parse_symmetry_matrices(text, spin=False)  {'sigma': (N,N), 'pi': ..., 'delta': ..., 'phi': ...}
                                           or None when -symmetry was not used
parse_charges(text)                        (charges (N,), spins (N,))
load_minpop(path, factor=2.0)              dict: bo, labels, numbers, classes, charges, spins

Bond orders follow the Gaussian convention of this package: off-diagonal
condensed elements times `factor` (default 2), diagonal zero. The class
matrices are scaled the same way, so sigma + pi + delta + phi == bo exactly.
"""

import re

import numpy as np

from .gaussian import read_output, parse_mbs_condensed, mbs_bond_orders

CLASSES = ("sigma", "pi", "delta", "phi")
GREEK = {"sigma": "\u03c3", "pi": "\u03c0", "delta": "\u03b4", "phi": "\u03c6"}

_Z = {"H": 1, "He": 2, "Li": 3, "Be": 4, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9,
      "Ne": 10, "Na": 11, "Mg": 12, "Al": 13, "Si": 14, "P": 15, "S": 16, "Cl": 17,
      "Ar": 18, "K": 19, "Ca": 20, "Sc": 21, "Ti": 22, "V": 23, "Cr": 24, "Mn": 25,
      "Fe": 26, "Co": 27, "Ni": 28, "Cu": 29, "Zn": 30, "Ga": 31, "Ge": 32, "As": 33,
      "Se": 34, "Br": 35, "Kr": 36, "Rb": 37, "Sr": 38, "Y": 39, "Zr": 40, "Nb": 41,
      "Mo": 42, "Tc": 43, "Ru": 44, "Rh": 45, "Pd": 46, "Ag": 47, "Cd": 48, "In": 49,
      "Sn": 50, "Sb": 51, "Te": 52, "I": 53, "Xe": 54, "Cs": 55, "Ba": 56, "La": 57,
      "Hf": 72, "Ta": 73, "W": 74, "Re": 75, "Os": 76, "Ir": 77, "Pt": 78, "Au": 79,
      "Hg": 80, "Tl": 81, "Pb": 82, "Bi": 83}

_RE_TOTAL = re.compile(r"^\s*MBS Condensed to atoms \(all electrons\):")
_RE_ROW = re.compile(r"^\s*(\d+)\s+([A-Z][a-z]?)\s+[-+]?\d")


def is_minpop_output(text):
    return "MinPop Analysis" in text


def _section_matrix(lines, start):
    """Parse the blocked matrix that starts after line `start`; None if the
    header line itself says the class is empty."""
    header = lines[start]
    if "below" in header or "none" in header:
        return "empty"
    sub = "\n".join(lines[start:start + 400])
    # reuse the Gaussian parser by giving it a fake total header
    fake = re.sub(r"^.*$", " MBS Condensed to atoms (all electrons):", sub, count=1, flags=re.M)
    return parse_mbs_condensed(fake)


def parse_labels(text):
    """Atom labels from the rows of the first condensed-to-atoms matrix."""
    lines = text.splitlines()
    hits = [i for i, ln in enumerate(lines) if _RE_TOTAL.search(ln)]
    if not hits:
        return None
    labels = {}
    for ln in lines[hits[0] + 1:]:
        m = _RE_ROW.match(ln)
        if m:
            labels.setdefault(int(m.group(1)), m.group(2))
        elif ln.strip() and not re.match(r"^\s*(\d+\s*)+$", ln) and labels:
            break
    if not labels:
        return None
    n = max(labels)
    return [f"{labels[i]}{i}" for i in range(1, n + 1)]


def parse_symmetry_matrices(text, spin=False):
    """
    Symmetry-resolved condensed-to-atoms matrices from a MinPop -symmetry run.

    Returns {'sigma': M, 'pi': M, 'delta': M, 'phi': M} (full symmetric
    (N, N) arrays, zero diagonal; an empty class is an all-zero matrix), or
    None if the report has no symmetry section.
    """
    lines = text.splitlines()
    what = "Atomic-Atomic Spin Densities" if spin else "Condensed to atoms (all electrons)"
    out, n = {}, None
    for cls in CLASSES:
        pat = re.compile(rf"^\s*MBS {GREEK[cls]} {re.escape(what)}")
        hits = [i for i, ln in enumerate(lines) if pat.search(ln)]
        if not hits:
            return None if cls == "sigma" else _finish(out, n)
        M = _section_matrix(lines, hits[-1])
        if isinstance(M, np.ndarray):
            n = M.shape[0]
            out[cls] = M
        else:
            out[cls] = "empty"
    return _finish(out, n)


def _finish(out, n):
    if n is None:
        n = 1
    for cls in CLASSES:
        if cls not in out or isinstance(out[cls], str):
            out[cls] = np.zeros((n, n))
        np.fill_diagonal(out[cls], 0.0)
    return out


def parse_charges(text):
    """Mulliken charges and spin populations, (N,) each, or (None, None)."""
    lines = text.splitlines()
    hits = [i for i, ln in enumerate(lines) if "MBS Mulliken charges and spin" in ln]
    if not hits:
        return None, None
    q, s = [], []
    for ln in lines[hits[-1] + 2:]:
        toks = ln.split()
        if len(toks) >= 4 and toks[0].isdigit():
            q.append(float(toks[2]))
            s.append(float(toks[3]))
        elif q:
            break
    return np.array(q), np.array(s)


def load_minpop(path, factor=2.0):
    """
    Read one MinPop report.

    Returns dict with
      bo       (N,N) bond-order matrix (condensed off-diagonals x factor)
      labels   ['O1', ...]
      numbers  atomic numbers or None
      classes  {'sigma','pi','delta','phi'} -> (N,N) bond-order matrices, or None
      spin_classes  same for the spin density, or None
      charges, spins  (N,) arrays or None
    """
    text = read_output(path)
    if not is_minpop_output(text):
        raise ValueError(f"{path}: not a MinPop report")
    mbs = parse_mbs_condensed(text)
    if mbs is None:
        raise ValueError(f"{path}: no 'MBS Condensed to atoms' section found")
    bo = mbs_bond_orders(mbs, factor=factor)
    labels = parse_labels(text) or [str(i + 1) for i in range(bo.shape[0])]
    numbers = None
    syms = [re.sub(r"\d", "", l) for l in labels]
    if all(s in _Z for s in syms):
        numbers = np.array([_Z[s] for s in syms])
    classes = parse_symmetry_matrices(text)
    if classes is not None:
        classes = {k: mbs_bond_orders(v, factor=factor) for k, v in classes.items()}
    spin_classes = parse_symmetry_matrices(text, spin=True)
    if spin_classes is not None:
        spin_classes = {k: mbs_bond_orders(v, factor=factor) for k, v in spin_classes.items()}
    q, s = parse_charges(text)
    return {"bo": bo, "labels": labels, "numbers": numbers, "classes": classes,
            "spin_classes": spin_classes, "charges": q, "spins": s, "mbs": mbs}
