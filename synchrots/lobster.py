"""
Read LOBSTER (periodic DFT, VASP + LOBSTER) bond-order lists.

LOBSTER writes one line per atom pair and periodic image to ICOBILIST.lobster,
ICOOPLIST.lobster and ICOHPLIST.lobster:

    No.  atomA  atomB  distance  tx ty tz  value [value_spin2]

With `orbitalwise` in lobsterin the same files also carry one line per orbital
pair (labels like Pt1_5d_xy); those lines are not part of the atom-pair matrix
but give an additive orbital-shell split (s-s, s-d, p-d, d-d, ...).

Three indices are read; the matrix is chosen with `index`:

    icobi   bond index (default): the robust periodic bond order, >= 0
    icoop   overlap population (the EHT / Mulliken bond order), the only one
            with an antibonding sign; unreliable on 3d metals (Cu, Ni), where
            symmetry-equivalent bonds scatter by factors of 2-4
    icohp   -ICOHP in eV, sign-flipped so that larger = stronger; an
            energy-weighted index rather than a bond order

The reader returns the matrix in POSCAR order with LOBSTER's global atom
numbering (Pt1 ... Pt36, H37), plus charges (CHARGE.lobster), the cell and
Cartesian positions (CONTCAR, else POSCAR), the DFT energy (OUTCAR) and the
charge spilling (lobsterout). Spins and periodic images are summed by default.

For a slab the total matrix is split additively by pair type into
'adsorbate' (adsorbate-adsorbate pairs), 'interface' (metal-adsorbate) and
'lattice' (metal-metal) class matrices, which feed the same class machinery
as MinPop's sigma/pi/delta/phi split (synchrots.bonding_by_class).

Functions
---------
is_lobster_dir(path)                         True when `path` holds LOBSTER lists (or a lobster/ subfolder does)
read_lobster_dir(path, index='icobi', ...)   dict: bo, labels, symbols, classes, orbital_classes, charges, ...
lobster_matrix(path, **kw)                   (matrix, labels), for load_three
read_list_rows(path)                         the raw rows of one I*LIST.lobster file
pair_matrix(rows, n, ...)                    atom-pair matrix from the rows
shell_matrices(rows, n, ...)                 {'s-s', 's-d', ...} from the orbitalwise rows
classes_for_slab(matrix, labels, ...)        {'adsorbate', 'interface', 'lattice'} additive split
noise_floor(mats, min_dp)                    hold pairs with |dP| < min_dp at their reactant value
read_scale(path_or_dict)                     {(elemA, elemB): factor} from a CSV
unwrap_path(xyzs, cell)                      minimum-image unwrapping of a sequence of geometries
icoop_warning(symbols)                       the 3d-metal warning text, or None
"""

import csv
import os
import re
import warnings

import numpy as np

__all__ = ["METALS", "INDEX_FILES", "PAIR_CLASSES", "is_lobster_dir", "read_lobster_dir",
           "lobster_matrix", "read_list_rows", "pair_matrix", "shell_matrices", "classes_for_slab",
           "pair_class_masks", "noise_floor", "read_scale", "apply_scale", "parse_select", "read_poscar",
           "read_charges", "read_outcar_energy", "read_spilling", "unwrap_path", "icoop_warning"]

METALS = ("Cu", "Ag", "Au", "Ni", "Pd", "Pt")
METALS_3D = ("Cu", "Ni")
INDEX_FILES = {"icobi": "ICOBILIST.lobster", "icoop": "ICOOPLIST.lobster", "icohp": "ICOHPLIST.lobster"}
INDEX_NAMES = {"icobi": "ICOBI", "icoop": "ICOOP", "icohp": "-ICOHP (eV)"}
PAIR_CLASSES = ("adsorbate", "interface", "lattice")
EV_TO_HARTREE = 1.0 / 27.211386245988

_ATOM = re.compile(r"^([A-Z][a-z]?)(\d+)$")
_ORB = re.compile(r"^([A-Z][a-z]?)(\d+)_(\d)([spdf])(?:_\S*)?$")
_SHELLS = "spdf"


# ---------------------------------------------------------------------------
# detection and file layout
# ---------------------------------------------------------------------------
def _has_lists(d):
    return os.path.isdir(d) and any(os.path.isfile(os.path.join(d, f)) for f in INDEX_FILES.values())


def resolve_dirs(path):
    """(lobster_dir, vasp_dir): where the I*LIST files are, and where POSCAR/CONTCAR/OUTCAR are looked for first."""
    p = str(path)
    if _has_lists(p):
        return p, p
    sub = os.path.join(p, "lobster")
    if _has_lists(sub):
        return sub, p
    raise FileNotFoundError(f"{path}: no ICOBILIST/ICOOPLIST/ICOHPLIST.lobster here or in a lobster/ subfolder")


def is_lobster_dir(path):
    """True for a directory holding LOBSTER lists, directly or in a lobster/ subfolder."""
    try:
        resolve_dirs(path)
        return True
    except (FileNotFoundError, NotADirectoryError, TypeError):
        return False


def _first(*cands):
    for c in cands:
        if c and os.path.isfile(c):
            return c
    return None


# ---------------------------------------------------------------------------
# the list files
# ---------------------------------------------------------------------------
def read_list_rows(path):
    """
    Rows of an ICOBILIST / ICOOPLIST / ICOHPLIST file as tuples
    (i, j, distance, (tx, ty, tz), value, orb_i, orb_j), 1-based atom indices,
    value summed over spin columns. orb_i / orb_j are None for atom-pair rows
    and the orbital label tail ('6s', '5d_xy') for orbitalwise rows. The header
    and anything that is not a numbered row is skipped. Files without the
    translation columns (LOBSTER < 3) get (0, 0, 0).
    """
    rows = []
    with open(path) as fh:
        for line in fh:
            tok = line.split()
            if len(tok) < 5 or not tok[0].isdigit():
                continue
            a, b = tok[1], tok[2]
            ma, mb = _ATOM.match(a), _ATOM.match(b)
            oa = ob = None
            if not (ma and mb):
                ma, mb = _ORB.match(a), _ORB.match(b)
                if not (ma and mb):
                    continue
                oa, ob = a.split("_", 1)[1], b.split("_", 1)[1]
            i, j = int(ma.group(2)), int(mb.group(2))
            try:
                dist = float(tok[3])
            except ValueError:
                continue
            try:
                t = (int(tok[4]), int(tok[5]), int(tok[6]))
                vals = [float(x) for x in tok[7:]]
            except (ValueError, IndexError):
                t = (0, 0, 0)
                vals = [float(x) for x in tok[4:]]
            if not vals:
                continue
            rows.append((i, j, dist, t, float(sum(vals)), oa, ob))
    return rows


def _norm_key(i, j, t):
    """Unordered pair key: (min, max, translation seen from the lower index)."""
    if i <= j:
        return (i, j, tuple(t))
    return (j, i, tuple(-x for x in t))


def _accumulate(rows, n, sign, sum_translations, keyfun):
    """Shared core of pair_matrix / shell_matrices. keyfun(row) -> class name or None (skip)."""
    mats, seen, dup = {}, set(), 0
    best = {}                                        # (class, i, j) -> (dist, value) when not summing images
    for (i, j, dist, t, v, oa, ob) in rows:
        c = keyfun(oa, ob)
        if c is None or i == j:
            continue
        if not (1 <= i <= n and 1 <= j <= n):
            raise ValueError(f"atom index {max(i, j)} exceeds the {n} atoms of POSCAR")
        k = (c,) + _norm_key(i, j, t) + ((oa, ob) if oa else ())
        if k in seen:                                # the same pair listed twice (explicit cohpbetween + generator)
            dup += 1
            continue
        seen.add(k)
        M = mats.setdefault(c, np.zeros((n, n)))
        if sum_translations:
            M[i - 1, j - 1] += sign * v
            M[j - 1, i - 1] += sign * v
        else:
            bk = (c, min(i, j), max(i, j), oa, ob)
            if bk not in best or dist < best[bk][0] - 1e-6:
                best[bk] = (dist, sign * v)
            elif abs(dist - best[bk][0]) <= 1e-6:    # same image, another orbital pair: add
                best[bk] = (dist, best[bk][1] + sign * v)
    if not sum_translations:
        for (c, i, j, oa, ob), (dist, v) in best.items():
            mats[c][i - 1, j - 1] += v
            mats[c][j - 1, i - 1] += v
    return mats, dup


def pair_matrix(rows, n, sign=1.0, sum_translations=True):
    """
    (N, N) symmetric matrix from the atom-pair rows (orbitalwise rows are
    ignored). Periodic images of a pair are summed, or with
    sum_translations=False only the shortest image is kept. A pair listed twice
    with the same translation (an explicit `cohpbetween` line plus the
    generator) is counted once. Returns (matrix, number of duplicate rows).
    """
    mats, dup = _accumulate(rows, n, sign, sum_translations, lambda oa, ob: None if oa else "total")
    return mats.get("total", np.zeros((n, n))), dup


def _shell_class(oa, ob):
    if oa is None:
        return None
    la, lb = oa[1], ob[1]                            # '6s' -> 's', '5d_xy' -> 'd'
    a, b = sorted((la, lb), key=_SHELLS.index)
    return f"{a}-{b}"


def shell_matrices(rows, n, sign=1.0, sum_translations=True):
    """
    {'s-s', 's-p', 's-d', 'p-p', 'p-d', 'd-d', ...} -> (N, N) matrices from the
    orbitalwise rows, each class the sum over its orbital pairs. Empty dict when
    the file has no orbitalwise rows. The classes are an additive split of the
    atom-pair matrix; check it with the residual that read_lobster_dir reports.
    """
    mats, _ = _accumulate(rows, n, sign, sum_translations, _shell_class)
    order = [f"{a}-{b}" for ai, a in enumerate(_SHELLS) for b in _SHELLS[ai:]]
    return {c: mats[c] for c in order if c in mats}


# ---------------------------------------------------------------------------
# VASP / LOBSTER side files
# ---------------------------------------------------------------------------
def read_poscar(path):
    """(symbols, cell (3,3) rows a b c in Angstrom, Cartesian positions (N,3)) from POSCAR/CONTCAR (VASP 5 layout)."""
    with open(path) as fh:
        L = fh.read().splitlines()
    scale = float(L[1].split()[0])
    cell = np.array([[float(x) for x in L[k].split()[:3]] for k in (2, 3, 4)])
    if scale < 0:                                    # negative scale = target volume
        scale = (-scale / abs(np.linalg.det(cell))) ** (1.0 / 3.0)
    cell = cell * scale
    sp = L[5].split()
    cnt = [int(x) for x in L[6].split()]
    if not all(re.fullmatch(r"[A-Z][a-z]?", s) for s in sp):
        raise ValueError(f"{path}: VASP 4 POSCAR without a species line; add the element symbols on line 6")
    n = sum(cnt)
    symbols = [s for s, c in zip(sp, cnt) for _ in range(c)]
    k = 7
    if L[k].strip().lower().startswith("s"):
        k += 1
    direct = not L[k].strip().lower().startswith(("c", "k"))
    pos = np.array([[float(x) for x in L[k + 1 + a].split()[:3]] for a in range(n)])
    xyz = pos @ cell if direct else pos * scale
    return symbols, cell, xyz


def read_charges(path):
    """(Mulliken, Loewdin) charges from CHARGE.lobster, (N,) each, or (None, None)."""
    if not path or not os.path.isfile(path):
        return None, None
    q, l = [], []
    with open(path) as fh:
        for line in fh:
            tok = line.split()
            if len(tok) >= 4 and tok[0].isdigit():
                try:
                    q.append(float(tok[2])); l.append(float(tok[3]))
                except ValueError:
                    continue
    return (np.array(q), np.array(l)) if q else (None, None)


def read_outcar_energy(path):
    """Last 'energy  without entropy' of an OUTCAR, in eV, or None."""
    if not path or not os.path.isfile(path):
        return None
    e = None
    with open(path, errors="replace") as fh:
        for line in fh:
            if "energy  without entropy" in line or "energy without entropy" in line:
                m = re.search(r"without entropy\s*=\s*(-?\d+\.\d+)", line)
                if m:
                    e = float(m.group(1))
    return e


def read_spilling(path):
    """(charge spilling % per spin, total spilling % per spin, finished) from lobsterout; ([], [], None) without it."""
    if not path or not os.path.isfile(path):
        return [], [], None
    with open(path, errors="replace") as fh:
        t = fh.read()
    ch = [float(x) for x in re.findall(r"abs\.?\s*charge\s*spilling[^0-9]*([\d.]+)\s*%", t, re.I)]
    tot = [float(x) for x in re.findall(r"abs\.?\s*total\s*spilling[^0-9]*([\d.]+)\s*%", t, re.I)]
    return ch[:2], tot[:2], "finished" in t.lower()


# ---------------------------------------------------------------------------
# options: select, scale, classes, noise floor
# ---------------------------------------------------------------------------
def parse_select(spec, n):
    """'1-9,37,38' (1-based, inclusive ranges) -> sorted 0-based indices; None or '' -> all."""
    if spec is None or spec == "" or spec == "all":
        return list(range(n))
    if not isinstance(spec, str):
        return sorted({int(k) - 1 for k in spec})
    idx = set()
    for part in spec.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            a, b = part.split("-")
            idx.update(range(int(a) - 1, int(b)))
        else:
            idx.add(int(part) - 1)
    bad = [k + 1 for k in idx if not 0 <= k < n]
    if bad:
        raise ValueError(f"select: atoms {bad} do not exist ({n} atoms)")
    return sorted(idx)


def read_scale(src):
    """
    {('Pt', 'H'): 1.49, ...} with both orders of each pair, from a CSV with
    columns elemA, elemB, factor (header optional, '#' comments allowed) or
    from a dict {(elemA, elemB): factor}. Each pair's bond order is divided by
    its factor (apply_scale), which puts bond types with different
    ICOBI-per-bond-order ratios on one scale.
    """
    table = {}
    if isinstance(src, dict):
        items = [(a, b, float(f)) for (a, b), f in src.items()]
    else:
        items = []
        with open(src, newline="") as fh:
            for row in csv.reader(fh):
                row = [c.strip() for c in row if c.strip()]
                if not row or row[0].startswith("#"):
                    continue
                if len(row) < 3:
                    raise ValueError(f"{src}: need three columns elemA, elemB, factor; got {row}")
                try:
                    f = float(row[2])
                except ValueError:
                    continue                        # header line
                items.append((row[0], row[1], f))
    for a, b, f in items:
        if f == 0:
            raise ValueError(f"scale factor for {a}-{b} is zero")
        table[(a, b)] = f
        table[(b, a)] = f
    return table


def apply_scale(M, symbols, scale):
    """
    Divide every pair by its element-pair factor. Returns (matrix, unknown)
    where unknown is the sorted list of element pairs present in M (nonzero)
    for which the table has no factor; those keep factor 1.
    """
    M = np.array(M, dtype=float)
    n = len(symbols)
    F = np.ones((n, n))
    unknown = set()
    for i in range(n):
        for j in range(i + 1, n):
            f = scale.get((symbols[i], symbols[j]))
            if f is None:
                if M[i, j] != 0:
                    unknown.add(tuple(sorted((symbols[i], symbols[j]))))
                continue
            F[i, j] = F[j, i] = f
    return M / F, sorted(unknown)


def pair_class_masks(labels, metals=METALS):
    """{'adsorbate', 'interface', 'lattice'} -> boolean (N, N) masks of the pair types (diagonal False)."""
    sym = [re.sub(r"\d", "", l) for l in labels]
    m = np.array([s in set(metals) for s in sym])
    n = len(sym)
    off = ~np.eye(n, dtype=bool)
    MM = m[:, None] & m[None, :]
    AA = ~m[:, None] & ~m[None, :]
    return {"adsorbate": AA & off, "interface": ~(MM | AA) & off, "lattice": MM & off}


def classes_for_slab(matrix, labels, geometry=None, metals=METALS):
    """
    Additive split of a bond-order matrix by pair type:
      adsorbate  pairs of two non-metal atoms (the adsorbate's own bonds)
      interface  metal-adsorbate pairs
      lattice    metal-metal pairs
    adsorbate + interface + lattice == matrix exactly. `metals` names the
    lattice elements (default Cu Ag Au Ni Pd Pt); every other element is
    adsorbate. `geometry` is accepted for future layer-resolved splits and is
    not used. Classes with no pairs are still returned (all zero) so that every
    image carries the same class set.
    """
    M = np.asarray(matrix, dtype=float)
    masks = pair_class_masks(labels, metals)
    return {c: np.where(masks[c], M, 0.0) for c in PAIR_CLASSES}


def noise_floor(mats, min_dp, classes=None):
    """
    Hold every pair whose product change |B_P - B_R| is below `min_dp` at its
    reactant value in every image, so that it drops out of n_TS (dP = dT = 0)
    while its bond order still appears in the views. `mats` is the path-ordered
    list of matrices (reactant first, product last); `classes`, when given, is
    the parallel list of class dicts and is treated the same way.

    Returns (mats, classes, info) with info = {'min_dp', 'n_dropped' (unique
    pairs), 'n_kept', 'sum_abs_dp' (of the dropped pairs), 'weight_share'
    (dropped sum dP^2 over the total sum dP^2 before dropping), 'pairs'
    (indices of dropped pairs)}.
    """
    mats = [np.array(m, dtype=float) for m in mats]
    R, P = mats[0], mats[-1]
    dP = P - R
    np.fill_diagonal(dP, 0.0)
    small = (np.abs(dP) < float(min_dp)) & (dP != 0)
    tot = float((dP ** 2).sum())
    iu = np.triu_indices(R.shape[0], 1)
    info = {"min_dp": float(min_dp), "n_dropped": int(small[iu].sum()),
            "n_kept": int(((dP != 0) & ~small)[iu].sum()),
            "sum_abs_dp": float(np.abs(dP[small]).sum() / 2.0),
            "weight_share": float((dP[small] ** 2).sum() / tot) if tot > 0 else 0.0,
            "pairs": [(int(i), int(j)) for i, j in zip(*iu) if small[i, j]]}
    if min_dp <= 0 or not small.any():
        return mats, classes, info
    out = []
    for M in mats:
        M = M.copy()
        M[small] = R[small]
        out.append(M)
    cls_out = None
    if classes is not None:
        cls_out = []
        for ck in classes:
            d = {}
            for c, M in ck.items():
                M = np.array(M, dtype=float)
                M[small] = np.asarray(classes[0][c], dtype=float)[small]
                d[c] = M
            cls_out.append(d)
    return out, cls_out, info


def noise_floor_line(info):
    """One sentence describing noise_floor()'s effect."""
    if info["min_dp"] <= 0:
        return None
    return (f"Noise floor |ΔB| < {info['min_dp']:g}: {info['n_dropped']} pairs dropped from n_TS "
            f"({info['n_kept']} kept; the dropped pairs carry Σ|ΔB| = {info['sum_abs_dp']:.3f}, "
            f"{100 * info['weight_share']:.1f} % of ΣΔB²). Their bond orders are held at the reactant value.")


# ---------------------------------------------------------------------------
# geometry helpers
# ---------------------------------------------------------------------------
def unwrap_path(xyzs, cell):
    """
    Minimum-image unwrapping of a sequence of Cartesian geometries: every atom
    of image k is shifted by lattice vectors to the image nearest its position
    in image k-1, so an adsorbate crossing the cell boundary does not jump.
    """
    cell = np.asarray(cell, float)
    inv = np.linalg.inv(cell)
    out = [np.array(xyzs[0], dtype=float)]
    for X in xyzs[1:]:
        X = np.array(X, dtype=float)
        d = X - out[-1]
        f = d @ inv
        X = X - np.round(f) @ cell
        out.append(X)
    return out


def icoop_warning(symbols):
    """Warning text when ICOOP is requested on a system with Cu or Ni, else None."""
    bad = sorted(set(symbols) & set(METALS_3D))
    if not bad:
        return None
    return (f"periodic ICOOP is not reliable on 3d metals ({', '.join(bad)} present): symmetry-equivalent "
            f"bonds scatter by factors of 2-4 for a projection reason no LOBSTER setting cures. Use --index "
            f"icobi for n_TS; ICOOP is trustworthy on Pt, Pd, Ag and Au slabs.")


# ---------------------------------------------------------------------------
# the reader
# ---------------------------------------------------------------------------
def read_lobster_dir(path, index="icobi", select=None, sum_translations=True, min_abs=0.0, scale=None,
                     metals=METALS, orbital_classes=True, shell_tol=1e-3):
    """
    Read one LOBSTER directory (the VASP run folder, or one with a lobster/
    subfolder) into a bond-order matrix and its side data.

    index            'icobi' (default), 'icoop' or 'icohp' (-ICOHP, sign-flipped)
    select           atoms to keep: '1-9,37,38' (1-based) or an iterable of
                     1-based indices; labels keep their original numbers
    sum_translations sum the periodic images of every pair (default); False
                     keeps the shortest image only
    min_abs          zero every pair with |value| below this
    scale            CSV path or {(elemA, elemB): factor}: each pair is divided
                     by its element-pair factor (read_scale); pairs without a
                     factor keep 1 and are listed under 'unscaled_pairs'
    metals           lattice elements for the pair-type classes
    orbital_classes  also build the orbital-shell split from orbitalwise rows

    Returns dict with
      bo            (N, N) symmetric matrix, zero diagonal
      labels        ['Pt1', ..., 'H37'] in POSCAR order, LOBSTER numbering
      symbols       element per atom
      classes       {'adsorbate', 'interface', 'lattice'} additive split of bo
      orbital_classes  {'s-s', 's-d', ...} additive split of bo, or None when
                    the file has no orbitalwise rows or the split does not
                    close to within shell_tol (then a warning is issued)
      shell_residual  max |sum of shell classes - bo| before the check, or None
      charges, loewdin  (N,) Mulliken and Loewdin charges or None
      cell          (3, 3) lattice vectors (rows) in Angstrom
      xyz           (N, 3) Cartesian positions from CONTCAR, else POSCAR
      energy        DFT energy in hartree (for the report's energy layer) or None
      energy_eV     the same in eV
      spilling      [spin1, spin2] charge spilling in %, [] if lobsterout is absent
      total_spilling  the same for the total spilling
      finished      lobsterout says finished, or None
      index, index_name, files, select, sum_translations, duplicates,
      unscaled_pairs, warnings
    """
    index = str(index).lower()
    if index not in INDEX_FILES:
        raise ValueError(f"index must be one of {sorted(INDEX_FILES)}, not {index!r}")
    lobdir, vaspdir = resolve_dirs(path)
    listfile = os.path.join(lobdir, INDEX_FILES[index])
    if not os.path.isfile(listfile):
        raise FileNotFoundError(f"{listfile} not found (LOBSTER wrote no {INDEX_FILES[index]} here)")
    geomfile = _first(os.path.join(vaspdir, "CONTCAR"), os.path.join(lobdir, "CONTCAR"),
                      os.path.join(vaspdir, "POSCAR"), os.path.join(lobdir, "POSCAR"))
    if geomfile is None or os.path.getsize(geomfile) == 0:
        geomfile = _first(os.path.join(vaspdir, "POSCAR"), os.path.join(lobdir, "POSCAR"))
    if geomfile is None:
        raise FileNotFoundError(f"{path}: no CONTCAR or POSCAR for the atom labels")
    symbols, cell, xyz = read_poscar(geomfile)
    n = len(symbols)
    labels = [f"{s}{k + 1}" for k, s in enumerate(symbols)]
    sign = -1.0 if index == "icohp" else 1.0
    rows = read_list_rows(listfile)
    bo, dup = pair_matrix(rows, n, sign=sign, sum_translations=sum_translations)
    np.fill_diagonal(bo, 0.0)
    warns = []
    orb = None
    resid = None
    if orbital_classes:
        shells = shell_matrices(rows, n, sign=sign, sum_translations=sum_translations)
        if shells:
            resid = float(np.abs(sum(shells.values()) - bo).max())
            if resid <= shell_tol:
                orb = shells
            else:
                msg = (f"{listfile}: the orbitalwise rows sum to the atom-pair values only to {resid:.4f} "
                       f"(> {shell_tol:g}); the orbital-shell split is dropped")
                warns.append(msg)
                warnings.warn(msg, stacklevel=2)
    if index == "icoop":
        w = icoop_warning(symbols)
        if w:
            warns.append(w)
            warnings.warn(w, stacklevel=2)
    unscaled = []
    if scale is not None:
        table = scale if isinstance(scale, dict) and all(isinstance(k, tuple) for k in scale) else read_scale(scale)
        bo, unscaled = apply_scale(bo, symbols, table)
        if orb:
            orb = {c: apply_scale(M, symbols, table)[0] for c, M in orb.items()}
    if min_abs > 0:
        keep = np.abs(bo) >= min_abs
        bo = np.where(keep, bo, 0.0)
        if orb:
            orb = {c: np.where(keep, M, 0.0) for c, M in orb.items()}
    q, lw = read_charges(_first(os.path.join(lobdir, "CHARGE.lobster"), os.path.join(vaspdir, "CHARGE.lobster")))
    if q is not None and len(q) != n:
        q = lw = None
    e_ev = read_outcar_energy(_first(os.path.join(vaspdir, "OUTCAR"), os.path.join(lobdir, "OUTCAR")))
    spill, tot_spill, fin = read_spilling(_first(os.path.join(lobdir, "lobsterout"), os.path.join(vaspdir, "lobsterout")))
    keep = parse_select(select, n)
    sub = np.ix_(keep, keep)
    bo = bo[sub]
    labels = [labels[k] for k in keep]
    symbols = [symbols[k] for k in keep]
    xyz = xyz[keep]
    if orb:
        orb = {c: M[sub] for c, M in orb.items()}
    if q is not None:
        q, lw = q[keep], lw[keep]
    classes = classes_for_slab(bo, labels, metals=metals)
    return {"bo": bo, "labels": labels, "symbols": symbols, "classes": classes, "orbital_classes": orb,
            "shell_residual": resid, "charges": q, "loewdin": lw, "cell": cell, "xyz": xyz,
            "energy": None if e_ev is None else e_ev * EV_TO_HARTREE, "energy_eV": e_ev,
            "spilling": spill, "total_spilling": tot_spill, "finished": fin, "index": index, "index_name": INDEX_NAMES[index],
            "files": {"list": listfile, "geometry": geomfile}, "select": list(keep),
            "sum_translations": bool(sum_translations), "duplicates": dup,
            "unscaled_pairs": unscaled, "warnings": warns}


def lobster_matrix(path, **kw):
    """(matrix, labels) of one LOBSTER directory; keyword arguments as read_lobster_dir."""
    r = read_lobster_dir(path, **kw)
    return r["bo"], r["labels"]
