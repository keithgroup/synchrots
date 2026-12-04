"""SynchroTS -- transition-state progress (n_TS) and synchronicity from bond orders.

The analysis works on any bond-order matrices (MBS populations from Gaussian or
MinPop, Wiberg/NAO, IAO, Mayer, Pauling, ReaxFF, or saved matrices). MinPop
adds the sigma/pi/delta/phi decomposition, which gives the per-class analysis;
LOBSTER directories (periodic DFT) add the adsorbate/interface/lattice split."""

from .gaussian import (
    read_output,
    split_jobs,
    parse_mbs_condensed,
    mbs_bond_orders,
    parse_geometry,
    load_bond_orders,
)
from .minpop import (
    is_minpop_output,
    parse_symmetry_matrices,
    parse_charges,
    load_minpop,
)
from .sources import (
    pauling_from_xyz,
    wiberg_from_gaussian,
    mayer_from_gaussian,
    reaxff_from_lammps,
    load_matrix,
    load_three,
)
from .lobster import (
    is_lobster_dir,
    read_lobster_dir,
    lobster_matrix,
    classes_for_slab,
    noise_floor,
)
from .leffler import (
    intrinsic_barrier,
    leffler_alpha,
    compare_with_alpha,
    alpha_table,
    leffler_from_csv,
    alpha_pivot,
)
from .decompose import (
    class_order,
    bonding,
    decompose,
    bonding_by_class,
    class_table,
    imbalance,
    hammond_bond_order,
    imbalance_report,
    analyze_by_class,
    class_summary,
    analyze_matrices,
    analyze_files,
    bond_table,
    antibonding,
    antibonding_table,
    analyze_reaction,
    summary,
)

from .decompose import analyse_by_class, analyse_files, analyse_matrices, analyse_reaction  # old spellings
from .report import build_report, build_report_from_matrices, write_report
from .export import export_report, report_data

__version__ = "0.14.0"
__author__ = "Chinmay V. Mhatre, Barbaro Zulueta, John A. Keith"

__all__ = [
    "read_output", "split_jobs", "parse_mbs_condensed", "mbs_bond_orders",
    "parse_geometry", "load_bond_orders",
    "decompose", "bond_table", "antibonding", "antibonding_table",
    "analyze_reaction", "summary",
    "is_minpop_output", "parse_symmetry_matrices", "parse_charges", "load_minpop",
    "bonding_by_class", "class_table",
    "pauling_from_xyz", "wiberg_from_gaussian", "mayer_from_gaussian",
    "reaxff_from_lammps", "load_matrix", "load_three",
    "is_lobster_dir", "read_lobster_dir", "lobster_matrix", "classes_for_slab", "noise_floor",
    "imbalance", "hammond_bond_order", "imbalance_report",
    "intrinsic_barrier", "leffler_alpha", "compare_with_alpha", "alpha_table", "leffler_from_csv", "alpha_pivot",
    "analyze_by_class", "class_summary", "analyze_matrices", "analyze_files",
    "analyse_by_class", "analyse_matrices", "analyse_files", "analyse_reaction",
    "build_report", "build_report_from_matrices", "write_report", "export_report", "report_data",
]
