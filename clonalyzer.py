"""
Clonalyzer processing module – runs inside Pyodide (browser WebAssembly).

Returns all results as a Python dict that JavaScript converts to a JS object.
Plot data is returned as Plotly-compatible {traces, layout} dicts for
interactive rendering in the browser via Plotly.js.
"""

import io
import csv
import json
import math
import warnings as python_warnings
from itertools import islice
import numpy as np
import pandas as pd
from scipy import stats

# ── Constants ──────────────────────────────────────────────────────────────────
H_PER_DAY    = 24.0
PG_PER_G     = 1e12
PG_PER_MG    = 1e9
MMOL_TO_PMOL = 1e9

# Molar masses for mass→molar rate conversions (g/mol).
# pg/cell/day divided by g/mol yields pmol/cell/day exactly because:
#   (1e-12 g) / (g/mol) = 1e-12 mol = 1 pmol
MW_GLC = 180.156  # D-glucose
MW_LAC = 89.07    # lactate (C3H5O3-); use 90.08 only for lactic acid
MW_GLN = 146.14   # glutamine

# Carbon stoichiometry (mol C per mol metabolite)
C_GLC = 6.0
C_GLN = 5.0
C_LAC = 3.0

# Visual reference: cho-fedbatch-sfh/scripts/estilo.py.
PALETTE = ["#8f8d87", "#048f91", "#511992", "#b983fa",
           "#42627a", "#b46a43", "#7a8b48", "#b15b7a"]
SFH_CLONE_COLORS = {"WT": "#8f8d87", "3E8": "#048f91",
                    "2F2": "#511992", "4C3": "#b983fa"}
PLOT_FONT = 'Times New Roman, Liberation Serif, Times, serif'
CONTROL_COLOR = "#8f8d87"

# Columns that must be present in every dataset
REQUIRED_COLS = ["t_hr", "Clone", "Rep", "VCD"]
MEASUREMENT_COLS = ["DCD", "Viab_pct", "rP_mg_L", "Glc_g_L",
                    "Lac_g_L", "Gln_mM", "Glu_mM"]
REMOVED_COL = "Vol_Removed_mL"
INTERVAL_START = "interval_start_hr"
INTERVAL_DT = "interval_duration_h"

# Audit quantities share one basis throughout a culture: amounts + total
# cell-hours in fed-batch (including its initial batch period), concentrations
# + cell-density-hours in batch. Never sum IVCD and ITVC in the same window.
BALANCE_BASIS = "phase_balance_basis"
CELL_EXPOSURE = "phase_cell_integral"
THRESHOLD_VOLUME = "phase_threshold_volume_L"
D_GLC = "delta_Glc_balance"
D_LAC = "delta_Lac_balance"
D_GLN = "delta_Gln_balance"
D_GLU = "delta_Glu_balance"
D_PRODUCT = "delta_product_balance"
D_CELLS = "delta_viable_cells_balance"
D_CARBON = "delta_carbon_balance_pmol"
DEFAULT_MIN_GLC = 0.1   # g/L; configurable screening limit, not instrument precision
DEFAULT_MIN_GLN = 0.05  # mmol/L; same convention as the SFH analysis

PHASE_INTEGRAL = "integral"
PHASE_DURATION = "duration_weighted"
PHASE_METHODS = (PHASE_INTEGRAL, PHASE_DURATION)
DEFAULT_PHASE_METHOD = PHASE_INTEGRAL


def _check_phase_method(method):
    """Reject an unknown phase method instead of silently using the default."""
    if method not in PHASE_METHODS:
        raise ValueError(f"phase_method must be one of {PHASE_METHODS}, got {method!r}")
    return method

# Vol_mL is optional in Batch. Effective Fed-batch additionally requires the
# selected mode and actual post-feed markers; its phase summaries use ITVC.
VOL_COL = "Vol_mL"

# is_post_feed is optional; defaults to False when absent (batch/constant-volume datasets)
FEED_COL = "is_post_feed"

OPTIONAL_COLS = [
    "GFP_mean","GFP_std","TMRM_mean","TMRM_std",
    "Bodipy_mean","Bodipy_std","CellROX_mean","CellROX_std",
]

PROCESS_COLS = ["OsM", "pH", "O2", "CO2"]

SCENARIO_VAR   = "variable_volume"   # effective fed-batch
SCENARIO_CONST = "constant_volume"   # concentration-based batch

PHASE_EXP  = "Exponential"
PHASE_STAT = "Stationary"

# output column names
MU        = "mu_per_h"
QGLC      = "qGlc_pg_cell_day"
QLAC      = "qLac_pg_cell_day"
QGLC_PMOL = "qGlc_pmol_cell_day"
QLAC_PMOL = "qLac_pmol_cell_day"
QP        = "qP_pg_cell_day"
QGLN_H    = "qGln_pmol_cell_h"
QGLN_D    = "qGln_pmol_cell_day"
QGLU_H    = "qGlu_pmol_cell_h"
QGLU_D    = "qGlu_pmol_cell_day"
QC_SPEC   = "qC_specific_pmol_C_cell_day"
C_CUM     = "Cumulative_Carbon_mol"
C_TOTAL   = "Total_Carbon_mol"
Y_LG      = "Y_Lac_per_Glc_g_per_g"
Y_GQ      = "Y_Glu_per_Gln_mol_per_mol"
Y_XG      = "Y_cells_per_Glc_mmol"
Y_XE      = "Y_cells_per_Glu_mmol"
IVCD_INT  = "IVCD_interval_cells_h_per_mL"   # VCD trapezoid — constant-volume normalizer
IVCD_CUM  = "IVCD_cum_cells_h_per_mL"
IVCD_MEASURED = "IVCD_measured_cum_cells_h_per_mL"
ITVC_INT  = "ITVC_interval_cells_h"          # TC trapezoid  — variable-volume normalizer
ITVC_CUM  = "ITVC_cum_cells_h"
DGFP      = "dGFP_dt"
DTMRM     = "dTMRM_dt"
DBODIPY   = "dBodipy_dt"
DCELLROX  = "dCellROX_dt"
PHASE     = "Fase_Cultivo"

# Fluorescence channels: (intensity column, rate column, display label)
FLUOR_CHANNELS = [
    ("GFP_mean",     DGFP,     "GFP"),
    ("TMRM_mean",    DTMRM,    "TMRM"),
    ("Bodipy_mean",  DBODIPY,  "BODIPY"),
    ("CellROX_mean", DCELLROX, "CellROX"),
]

# plot specs grouped for visual separation in the UI.
# Each group: (section_title, [(column, y-label, filename-stem, ylim or None), ...])
TS_GROUPS = [
    ("Primary Variables", [
        ("VCD",         "VCD (cells/mL)",          "01_VCD",       None),
        ("Viab_pct",    "Viability (%)",            "02_Viability", [0, 100]),
        ("Glc_g_L",     "Glucose (g/L)",            "04_Glc",       None),
        ("Lac_g_L",     "Lactate (g/L)",            "05_Lac",       None),
        ("Gln_mM",      "Glutamine (mM)",           "06_Gln",       None),
        ("Glu_mM",      "Glutamate (mM)",           "07_Glu",       None),
        ("rP_mg_L",     "rP Titer (mg/L)",          "08_Product",   None),
        (VOL_COL,       "Volume (mL)",              "00b_Vol",      None),
    ]),
    ("Process Variables", [
        ("OsM",         "OsM (mOsm/kg)",           "00c_Osmolarity", None),
        ("pH",          "pH",                      "00d_pH",         None),
        ("O2",          "O2",                      "00e_O2",         None),
        ("CO2",         "CO2",                     "00f_CO2",        None),
    ]),
    ("Kinetic Parameters", [
        (MU,            "μ (1/h)",                  "03_Mu",        None),
        (QGLC_PMOL,     "qGlc (pmol/cell/day)",     "09_qGlc",      None),
        (QLAC_PMOL,     "qLac (pmol/cell/day)",     "10_qLac",      None),
        (QGLN_D,        "qGln (pmol/cell/day)",     "11_qGln",      None),
        (QGLU_D,        "qGlu (pmol/cell/day)",     "12_qGlu",      None),
        (QC_SPEC,       "qC (pmol C/cell/day)",     "12b_qC",       None),
        (QP,            "qP (pg/cell/day)",         "13_qP",        None),
        (Y_LG,          "Y Lac/Glc (g/g)",          "14_YLacGlc",   None),
        (Y_GQ,          "Y Glu/Gln (mol/mol)",      "15_YGluGln",   None),
        (Y_XG,          "Y cells/Glc (cells/mmol)", "15b_YCellsGlc", None),
        (Y_XE,          "Y cells/Glu (cells/mmol)", "15c_YCellsGlu", None),
        (IVCD_CUM,      "IVCD (cells·h/mL)",        "16_IVCD",      None),
        (ITVC_CUM,      "ITVC (cells·h)",           "16b_ITVC",     None),
        (C_CUM,         "Cumulative carbon consumed (mol C)", "16c_CumulativeCarbon", None),
        (C_TOTAL,       "Total carbon in reactor (mol C)", "16d_TotalCarbon", None),
    ]),
    ("Fluorescence – Intensity", [
        ("GFP_mean",    "GFP intensity (A.U.)",     "17_GFP",       None),
        ("TMRM_mean",   "TMRM intensity (A.U.)",    "18_TMRM",      None),
        ("Bodipy_mean", "BODIPY intensity (A.U.)",  "21_Bodipy",    None),
        ("CellROX_mean","CellROX intensity (A.U.)", "22_CellRox",   None),
    ]),
    ("Fluorescence – Rate of Change", [
        (DGFP,          "dGFP/dt (A.U./h)",         "19_dGFP_dt",   None),
        (DTMRM,         "dTMRM/dt (A.U./h)",        "20_dTMRM_dt",  None),
        (DBODIPY,       "dBODIPY/dt (A.U./h)",      "23_dBodipy_dt",None),
        (DCELLROX,      "dCellROX/dt (A.U./h)",     "24_dCellRox_dt",None),
    ]),
]

# bar chart specs grouped the same way.
# Each group: (section_title, [(summary_col, y-label, filename-stem), ...])
BAR_GROUPS = [
    ("Kinetic Parameters", [
        ("mu_exp",         "μ exp (1/h)",              "03_Mu_Exp"),
        ("qGlc_pmol_exp",  "qGlc exp (pmol/cell/day)", "09_qGlc_Exp"),
        ("qLac_pmol_exp",  "qLac exp (pmol/cell/day)", "10_qLac_Exp"),
        ("qP_exp",         "qP exp (pg/cell/day)",     "13_qP_Exp"),
        ("qGln_exp",       "qGln exp (pmol/cell/day)", "11_qGln_Exp"),
        ("qGlu_exp",       "qGlu exp (pmol/cell/day)", "12_qGlu_Exp"),
        ("qC_exp",         "qC exp (pmol C/cell/day)", "12b_qC_Exp"),
        ("Y_Lac_Glc_exp",  "Y Lac/Glc exp (g/g)",      "14_YLacGlc_Exp"),
        ("Y_Glu_Gln_exp",  "Y Glu/Gln exp (mol/mol)",  "15_YGluGln_Exp"),
        ("Y_cells_Glc_exp","Y cells/Glc exp (cells/mmol)", "15b_YCellsGlc_Exp"),
        ("Y_cells_Glu_exp","Y cells/Glu exp (cells/mmol)", "15c_YCellsGlu_Exp"),
    ]),
    ("Fluorescence – Rate of Change", [
        ("dGFP_dt_exp",    "dGFP/dt exp (A.U./h)",     "19_dGFP_dt_Exp"),
        ("dTMRM_dt_exp",   "dTMRM/dt exp (A.U./h)",    "20_dTMRM_dt_Exp"),
        ("dBODIPY_dt_exp", "dBODIPY/dt exp (A.U./h)",  "21_dBodipy_dt_Exp"),
        ("dCellROX_dt_exp","dCellROX/dt exp (A.U./h)", "22_dCellRox_dt_Exp"),
    ]),
]

# Maps fluorescence column names → channel label, used to filter intensity
# plots by the user's channel selection (fluor_set).
FLUOR_COL_TO_LABEL = {
    "GFP_mean":    "GFP",     DGFP:     "GFP",
    "TMRM_mean":   "TMRM",    DTMRM:    "TMRM",
    "Bodipy_mean": "BODIPY",  DBODIPY:  "BODIPY",
    "CellROX_mean":"CellROX", DCELLROX: "CellROX",
}

CORR_SPECS = [
    # Core metabolic / growth relationships
    (QGLC_PMOL, QLAC_PMOL, "qGlc (pmol/cell/day)", "qLac (pmol/cell/day)", "40_qGlc_vs_qLac"),
    (QGLN_D, QGLU_D, "qGln (pmol/cell/day)", "qGlu (pmol/cell/day)", "41_qGln_vs_qGlu"),
    (QGLC_PMOL, QGLN_D, "qGlc (pmol/cell/day)", "qGln (pmol/cell/day)", "42_qGlc_vs_qGln"),
    (MU, QGLC_PMOL, "μ (1/h)", "qGlc (pmol/cell/day)", "43_mu_vs_qGlc"),
    (MU, QGLN_D, "μ (1/h)", "qGln (pmol/cell/day)", "44_mu_vs_qGln"),
    (MU, Y_LG, "μ (1/h)", "Y Lac/Glc (g/g)", "45_mu_vs_YLacGlc"),
    (MU, Y_GQ, "μ (1/h)", "Y Glu/Gln (mol/mol)", "46_mu_vs_YGluGln"),
    (Y_LG, Y_GQ, "Y Lac/Glc (g/g)", "Y Glu/Gln (mol/mol)", "47_YLacGlc_vs_YGluGln"),
    (QP, QGLC_PMOL, "qP (pg/cell/day)", "qGlc (pmol/cell/day)", "48_qP_vs_qGlc"),
    (QP, QGLN_D, "qP (pg/cell/day)", "qGln (pmol/cell/day)", "49_qP_vs_qGln"),

    # Cytometry vs qP
    (QP, "GFP_mean", "qP (pg/cell/day)", "GFP (A.U.)", "60_qP_vs_GFP"),
    (QP, "TMRM_mean", "qP (pg/cell/day)", "TMRM (A.U.)", "61_qP_vs_TMRM"),
    (QP, "Bodipy_mean", "qP (pg/cell/day)", "BODIPY (A.U.)", "62_qP_vs_Bodipy"),
    (QP, "CellROX_mean", "qP (pg/cell/day)", "CellROX (A.U.)", "63_qP_vs_CellRox"),

    # Cytometry cross-correlations
    ("GFP_mean", "TMRM_mean", "GFP (A.U.)", "TMRM (A.U.)", "70_GFP_vs_TMRM"),
    ("GFP_mean", "Bodipy_mean", "GFP (A.U.)", "BODIPY (A.U.)", "71_GFP_vs_Bodipy"),
    ("GFP_mean", "CellROX_mean", "GFP (A.U.)", "CellROX (A.U.)", "72_GFP_vs_CellRox"),
    ("TMRM_mean", "Bodipy_mean", "TMRM (A.U.)", "BODIPY (A.U.)", "73_TMRM_vs_Bodipy"),
    ("TMRM_mean", "CellROX_mean", "TMRM (A.U.)", "CellROX (A.U.)", "74_TMRM_vs_CellRox"),
    ("Bodipy_mean", "CellROX_mean", "BODIPY (A.U.)", "CellROX (A.U.)", "75_Bodipy_vs_CellRox"),

    # Metabolites / titer vs cytometry
    ("Glc_g_L", "TMRM_mean", "Glucose (g/L)", "TMRM (A.U.)", "80_Glc_vs_TMRM"),
    ("Glc_g_L", "GFP_mean", "Glucose (g/L)", "GFP (A.U.)", "81_Glc_vs_GFP"),
    ("Glc_g_L", "Bodipy_mean", "Glucose (g/L)", "BODIPY (A.U.)", "82_Glc_vs_Bodipy"),
    ("Glc_g_L", "CellROX_mean", "Glucose (g/L)", "CellROX (A.U.)", "83_Glc_vs_CellRox"),

    ("Lac_g_L", "TMRM_mean", "Lactate (g/L)", "TMRM (A.U.)", "84_Lac_vs_TMRM"),
    ("Lac_g_L", "GFP_mean", "Lactate (g/L)", "GFP (A.U.)", "85_Lac_vs_GFP"),
    ("Lac_g_L", "Bodipy_mean", "Lactate (g/L)", "BODIPY (A.U.)", "86_Lac_vs_Bodipy"),
    ("Lac_g_L", "CellROX_mean", "Lactate (g/L)", "CellROX (A.U.)", "87_Lac_vs_CellRox"),

    ("Gln_mM", "TMRM_mean", "Glutamine (mM)", "TMRM (A.U.)", "88_Gln_vs_TMRM"),
    ("Gln_mM", "GFP_mean", "Glutamine (mM)", "GFP (A.U.)", "89_Gln_vs_GFP"),
    ("Gln_mM", "Bodipy_mean", "Glutamine (mM)", "BODIPY (A.U.)", "90_Gln_vs_Bodipy"),
    ("Gln_mM", "CellROX_mean", "Glutamine (mM)", "CellROX (A.U.)", "91_Gln_vs_CellRox"),

    ("Glu_mM", "TMRM_mean", "Glutamate (mM)", "TMRM (A.U.)", "92_Glu_vs_TMRM"),
    ("Glu_mM", "GFP_mean", "Glutamate (mM)", "GFP (A.U.)", "93_Glu_vs_GFP"),
    ("Glu_mM", "Bodipy_mean", "Glutamate (mM)", "BODIPY (A.U.)", "94_Glu_vs_Bodipy"),
    ("Glu_mM", "CellROX_mean", "Glutamate (mM)", "CellROX (A.U.)", "95_Glu_vs_CellRox"),

    ("rP_mg_L", "TMRM_mean", "rP Titer (mg/L)", "TMRM (A.U.)", "96_rP_vs_TMRM"),
    ("rP_mg_L", "GFP_mean", "rP Titer (mg/L)", "GFP (A.U.)", "97_rP_vs_GFP"),
    ("rP_mg_L", "Bodipy_mean", "rP Titer (mg/L)", "BODIPY (A.U.)", "98_rP_vs_Bodipy"),
    ("rP_mg_L", "CellROX_mean", "rP Titer (mg/L)", "CellROX (A.U.)", "99_rP_vs_CellRox"),
]

# phase → (Plotly marker symbol, Plotly line dash, short label)
_PHASE_STYLE = {
    PHASE_EXP:  ("circle",      "solid", "Exp"),
    PHASE_STAT: ("triangle-up", "dash",  "Stat"),
}

# Column catalogue for custom correlations
CUSTOM_CORR_COLS = [
    ("VCD (cells/mL)",           "VCD"),
    ("Viability (%)",            "Viab_pct"),
    ("μ (1/h)",                  MU),
    ("Glucose (g/L)",            "Glc_g_L"),
    ("Lactate (g/L)",            "Lac_g_L"),
    ("Glutamine (mM)",           "Gln_mM"),
    ("Glutamate (mM)",           "Glu_mM"),
    ("rP Titer (mg/L)",          "rP_mg_L"),
    ("OsM (mOsm/kg)",            "OsM"),
    ("pH",                       "pH"),
    ("O2",                       "O2"),
    ("CO2",                      "CO2"),
    ("qGlc (pmol/cell/day)",     QGLC_PMOL),
    ("qLac (pmol/cell/day)",     QLAC_PMOL),
    ("qGln (pmol/cell/day)",     QGLN_D),
    ("qGlu (pmol/cell/day)",     QGLU_D),
    ("qC (pmol C/cell/day)",     QC_SPEC),
    ("qP (pg/cell/day)",         QP),
    ("Y Lac/Glc (g/g)",          Y_LG),
    ("Y Glu/Gln (mol/mol)",      Y_GQ),
    ("Y cells/Glc (cells/mmol)", Y_XG),
    ("Y cells/Glu (cells/mmol)", Y_XE),
    ("IVCD (cells·h/mL)",        IVCD_CUM),
    ("ITVC (cells·h)",           ITVC_CUM),
    ("Cumulative carbon consumed (mol C)", C_CUM),
    ("Total carbon in reactor (mol C)", C_TOTAL),
    ("GFP intensity (A.U.)",     "GFP_mean"),
    ("TMRM intensity (A.U.)",    "TMRM_mean"),
    ("dGFP/dt (A.U./h)",         DGFP),
    ("dTMRM/dt (A.U./h)",        DTMRM),
    ("BODIPY intensity (A.U.)",  "Bodipy_mean"),
    ("CellROX intensity (A.U.)", "CellROX_mean"),
    ("dBODIPY/dt (A.U./h)",      DBODIPY),
    ("dCellROX/dt (A.U./h)",     DCELLROX),
]


# ── Helpers ────────────────────────────────────────────────────────────────────

def _palette(clones):
    """Keep the SFH clone identities even when a subset is loaded."""
    named = {c: SFH_CLONE_COLORS[str(c).removeprefix("clona_")]
             for c in clones if str(c).removeprefix("clona_") in SFH_CLONE_COLORS}
    available = [color for color in PALETTE if color not in named.values()] or PALETTE
    unnamed = [c for c in clones if c not in named]
    named.update({c: available[i % len(available)] for i, c in enumerate(unnamed)})
    return {c: named[c] for c in clones}


def _control_palette(base, control, control_color=CONTROL_COLOR):
    """Reserve gray for the control, keeping the underlying palette intact."""
    palette = dict(base)
    if control not in palette:
        return palette
    original = palette[control]
    palette[control] = control_color
    alternatives = [original] + PALETTE
    for clone, color in palette.items():
        if clone != control and color.lower() == CONTROL_COLOR:
            palette[clone] = next((c for c in alternatives
                                   if c.lower() != CONTROL_COLOR and c not in palette.values()), original)
    return palette

def _active_fluor(df, fluor_set=None):
    """Return list of (mean_col, rate_col, label) for channels that are both
    present in the dataframe AND enabled by the user selection (fluor_set).
    fluor_set=None means all channels that have data are included."""
    return [
        (mc, rc, lbl) for mc, rc, lbl in FLUOR_CHANNELS
        if mc in df.columns and df[mc].notna().any()
        and (fluor_set is None or lbl in fluor_set)
    ]

def _v(x):
    """Scalar → Python float; NaN/inf/None → None (JSON-safe)."""
    if x is None:
        return None
    try:
        f = float(x)
    except (TypeError, ValueError):
        return None
    return None if (math.isnan(f) or math.isinf(f)) else f

def _to_list(series):
    """Pandas Series → plain Python list with NaN/inf replaced by None."""
    return [_v(x) for x in series.tolist()]

def _std0(x):
    """Std value: NaN → 0.0 (for error bar arrays)."""
    v = _v(x)
    return 0.0 if v is None else v


# ── Loader ─────────────────────────────────────────────────────────────────────

def _load(csv_text: str, skip_first_row=None, fluor_set=None) -> pd.DataFrame:
    """Detect the delimiter and canonical header; never impute measurements.

    skip_first_row is retained for callers of the original API. A recognized
    header in either of the first two records takes precedence over that hint.
    """
    csv_text = str(csv_text).lstrip("\ufeff")
    candidates = []
    for delimiter in [",", ";", "\t"]:
        records = list(islice(csv.reader(io.StringIO(csv_text), delimiter=delimiter), 2))
        for row_no, record in enumerate(records):
            names = [c.strip() for c in record]
            score = len(set(REQUIRED_COLS) & set(names))
            candidates.append((score, row_no, delimiter, names))
    score, header_row, delimiter, names = max(candidates, key=lambda c: c[0])
    if score != len(REQUIRED_COLS):
        raise ValueError("Header not found. t_hr, Clone, Rep and VCD must appear in the first or "
                         "second row (delimiter: comma, semicolon or tab).")
    if len(names) != len(set(names)):
        raise ValueError("Duplicate column names in the header.")
    try:
        df = pd.read_csv(io.StringIO(csv_text), sep=delimiter, header=header_row,
                         dtype=str, keep_default_na=False)
    except pd.errors.ParserError as exc:
        raise ValueError("The CSV has rows with different field counts. "
                         "With decimal commas, use a semicolon as the delimiter.") from exc
    df.columns = names
    original_cols = set(names)
    if fluor_set is not None:
        enabled_columns = {col for mean, _, label in FLUOR_CHANNELS if label in fluor_set
                           for col in [mean, mean.replace("_mean", "_std")]}
        df = df.drop(columns=[col for col in OPTIONAL_COLS if col in df and col not in enabled_columns])
    df = df.apply(lambda s: s.str.strip()).replace("", np.nan).dropna(how="all")
    if df.empty:
        raise ValueError("The CSV contains no measurements.")
    warnings = []
    for col in ["Clone", "Rep"]:
        if df[col].isna().any():
            raise ValueError(f"{col}: empty identifiers.")
        df[col] = df[col].astype(str)
    if FEED_COL not in df:
        df[FEED_COL] = False
    else:
        tokens = df[FEED_COL].fillna("false").str.lower()
        true_values = {"true", "1", "si", "sí", "yes"}
        false_values = {"false", "0", "no"}
        invalid = ~tokens.isin(true_values | false_values)
        if invalid.any():
            raise ValueError("is_post_feed: use TRUE/FALSE, 1/0 or yes/no.")
        df[FEED_COL] = tokens.isin(true_values)
    numeric = (["t_hr", "VCD"] + MEASUREMENT_COLS + PROCESS_COLS +
               [VOL_COL, REMOVED_COL] + OPTIONAL_COLS)
    for col in numeric:
        if col not in df:
            if col in MEASUREMENT_COLS:
                df[col] = np.nan
            continue
        raw = df[col]
        values = pd.to_numeric(raw.astype(str).str.replace(",", ".", regex=False), errors="coerce")
        invalid = raw.notna() & (values.isna() | ~np.isfinite(values))
        if invalid.any():
            rows = (df.index[invalid] + header_row + 2).tolist()[:5]
            raise ValueError(f"{col}: non-numeric or infinite values in rows {rows}.")
        df[col] = values
    for col in ["t_hr", "VCD"]:
        if df[col].isna().any():
            raise ValueError(f"{col}: values cannot be empty.")
    nonnegative = ["t_hr", "VCD", "DCD", "rP_mg_L", "Glc_g_L", "Lac_g_L",
                   "Gln_mM", "Glu_mM", REMOVED_COL]
    for col in nonnegative:
        if col in df and (df[col] < 0).any():
            raise ValueError(f"{col}: negative values.")
    if VOL_COL in df and (df[VOL_COL].dropna() <= 0).any():
        raise ValueError("Vol_mL: volume must be greater than zero.")
    if ((df["Viab_pct"] < 0) | (df["Viab_pct"] > 100)).any():
        raise ValueError("Viab_pct: viability must be between 0 and 100.")
    if df.duplicated(["Clone", "Rep", "t_hr", FEED_COL]).any():
        raise ValueError("Duplicate samples for Clone × Rep × t_hr × is_post_feed. "
                         "Use distinct replicate identifiers; one pre/post pair per timepoint is allowed.")
    for col in MEASUREMENT_COLS + [c for c in OPTIONAL_COLS if c in df]:
        count = int(df[col].isna().sum())
        if count:
            warnings.append(f"{col}: {count}/{len(df)} values not measured; they are neither filled in nor treated as zero.")
    keys = ["Clone", "Rep", "t_hr"]
    pre_keys = pd.MultiIndex.from_frame(df.loc[~df[FEED_COL], keys])
    post_keys = pd.MultiIndex.from_frame(df.loc[df[FEED_COL], keys])
    unpaired = int((~post_keys.isin(pre_keys)).sum())
    if unpaired:
        warnings.append(f"{unpaired} post-feed samples have no pre-feed partner at the same time: "
                        "the interval ending in them is excluded because it contains a feed.")
    df = df.sort_values(["Clone", "Rep", "t_hr", FEED_COL], kind="stable").reset_index(drop=True)
    df.attrs["has_vol_col"] = VOL_COL in original_cols
    df.attrs["has_feed_col"] = FEED_COL in original_cols
    df.attrs["has_true_postfeed"] = bool(df[FEED_COL].any())
    df.attrs["warnings"] = warnings
    df.attrs["input_format"] = {"delimiter": delimiter, "header_row": header_row + 1}
    return df


# ── Kinetics ───────────────────────────────────────────────────────────────────

def _compute(df: pd.DataFrame, exp_start: float, exp_end: float,
             use_volume: bool = True, fluor_set=None,
             volume_after_sampling: bool = True, feed_start_hr=None,
             min_delta_glucose=DEFAULT_MIN_GLC, min_delta_glutamine=DEFAULT_MIN_GLN,
             phase_method=DEFAULT_PHASE_METHOD) -> pd.DataFrame:
    """
    Compute kinetic and metabolic parameters for every consecutive interval
    within each Clone × Rep group.

    Two calculation modes selected by the user:
    ────────────────────────────────────────────────────
    • batch / constant_volume  (use_volume=False, default):
        - No volume data used at all.
        - ΔIVCD = (VCD_1 + VCD_2) / 2 × Δt
        - q_i   = ΔC_i / ΔIVCD
        - Correct for batch cultures and for the initial batch phase
          of fed-batch cultures, where concentration changes reflect
          cellular activity alone (no feed dilution).

    • fed_batch / hybrid  (use_volume=True, Vol_mL and is_post_feed required):
        Per Clone × Rep group, detects the first feed event
        (first row where is_post_feed=True) and applies TWO methods:

        ① Before the first feed event → concentration-based (same as batch)
          Avoids overestimating q during the initial batch phase, when
          volume only decreases from sampling (not from feed additions).

        ② From the first feed event onwards → mass-balance:
            TC    = VCD × V          (total viable cells in reactor)
            M_i   = C_i × V          (total mass / moles of metabolite i)
            ΔITVC = (TC_1 + TC_2) / 2 × Δt
            q_i   = ΔM_i / ΔITVC
          Necessary when feed additions dilute substrates/products,
          making raw concentration changes a poor proxy for cellular rates.

    μ always uses VCD (concentration-based) regardless of mode.
    Using TC for μ produces spurious negative values when volume drops.
    """
    df = df.copy()
    min_delta_glucose, min_delta_glutamine = _yield_limits(min_delta_glucose, min_delta_glutamine)

    # ── Scenario detection ────────────────────────────────────────────────────
    # has_vol_global: fed-batch mode requested AND Vol_mL is present.
    # Per-interval use_mass_balance flag is set inside the group loop.
    has_vol_global = (VOL_COL in df.columns) and bool(use_volume)
    manual_feed_start = None
    if has_vol_global and feed_start_hr is not None:
        manual_feed_start = float(feed_start_hr)
        if not math.isfinite(manual_feed_start) or manual_feed_start < 0:
            raise ValueError("Feeding onset must be a finite hour ≥ 0.")
    active_fluor = _active_fluor(df, fluor_set)

    out_cols = [INTERVAL_START, INTERVAL_DT, MU, QGLC, QLAC, QGLC_PMOL, QLAC_PMOL, QP,
                QGLN_H, QGLN_D, QGLU_H, QGLU_D,
                Y_LG, Y_GQ, Y_XG, Y_XE, IVCD_INT, IVCD_CUM,
                CELL_EXPOSURE, THRESHOLD_VOLUME, D_GLC, D_LAC, D_GLN,
                D_GLU, D_PRODUCT, D_CELLS]
    if has_vol_global:
        out_cols += [ITVC_INT, ITVC_CUM]
    out_cols += [rc for _, rc, _ in active_fluor]
    for col in out_cols:
        df[col] = np.nan
    df["calculation_basis"] = "no_interval"
    df[BALANCE_BASIS] = "amount" if has_vol_global else "concentration"

    for (clone, _rep), grp in df.groupby(["Clone","Rep"], sort=False):
        idx = grp.index.tolist()
        ivcd_cum = itvc_cum = 0.0
        df.at[idx[0], IVCD_CUM] = 0.0
        if has_vol_global:
            df.at[idx[0], ITVC_CUM] = 0.0

        # ── First feed event (fed-batch mode only) ────────────────────────────
        # Mass balance is applied only from the first is_post_feed=True row
        # onwards. Before that the culture behaves as a batch (no dilution from
        # feed additions), so concentration-based q is more accurate.
        t_first_feed = np.inf
        if has_vol_global:
            post_feed = grp[grp[FEED_COL] == True]
            if not post_feed.empty:
                t_first_feed = float(post_feed["t_hr"].min())
            if manual_feed_start is not None:
                if manual_feed_start > t_first_feed:
                    raise ValueError(f"The feeding onset given ({manual_feed_start:g} h) is later than a "
                                     f"post-feed sample of {clone}, replicate {_rep} "
                                     f"({t_first_feed:g} h). Check the hour or the CSV markers.")
                t_first_feed = manual_feed_start

        for k in range(1, len(idx)):
            ip, ic = idx[k-1], idx[k]
            rp, rc = df.loc[ip], df.loc[ic]
            df.at[ic, IVCD_CUM] = ivcd_cum
            if has_vol_global:
                df.at[ic, ITVC_CUM] = itvc_cum

            # A feed jump cannot be interpreted as biological activity in either mode.
            if rc[FEED_COL]:
                df.at[ic, "calculation_basis"] = "feed_event_excluded"
                continue
            dt = rc["t_hr"] - rp["t_hr"]
            if dt <= 0:
                continue
            df.at[ic, INTERVAL_START] = rp["t_hr"]
            df.at[ic, INTERVAL_DT] = dt

            # An onset without a measured post-feed endpoint mixes feed input
            # with biological activity. Do not infer metabolism across that jump.
            if manual_feed_start is not None and (
                rp["t_hr"] < manual_feed_start < rc["t_hr"] or
                (rp["t_hr"] == manual_feed_start and not rp[FEED_COL])
            ):
                df.at[ic, "calculation_basis"] = "feed_boundary_excluded"
                ivcd_cum = itvc_cum = np.nan
                df.at[ic, IVCD_CUM] = np.nan
                if has_vol_global:
                    df.at[ic, ITVC_CUM] = np.nan
                continue

            v1, v2 = rp["VCD"], rc["VCD"]

            # ── μ: ALWAYS VCD-based  (PDF §2.1 / §3.4) ───────────────────────
            # Using TC for μ produces spurious negative values whenever volume
            # drops (e.g. sampling removes medium), confusing dilution with death.
            if pd.notna(v1) and pd.notna(v2) and v1 > 0 and v2 > 0:
                df.at[ic, MU] = np.log(v2 / v1) / dt

            # ── IVCD: always computed  (PDF §2.2) ─────────────────────────────
            # IVCD_2 = IVCD_1 + (VCD_1 + VCD_2)/2 × Δt
            ivcd_int  = 0.5 * (v1 + v2) * dt
            ivcd_cum += ivcd_int
            df.at[ic, IVCD_INT] = ivcd_int
            df.at[ic, IVCD_CUM] = ivcd_cum

            # ── Fluorescence rates of change ──────────────────────────────────
            for mean_col, rate_col, _ in active_fluor:
                f1, f2 = rp[mean_col], rc[mean_col]
                if pd.notna(f1) and pd.notna(f2):
                    df.at[ic, rate_col] = (f2 - f1) / dt
            # Mass balance only when: fed-batch mode enabled AND Vol_mL present
            # AND the interval starts at or after the first feed event.
            use_mass_balance = has_vol_global and (rp["t_hr"] >= t_first_feed)
            df.at[ic, "calculation_basis"] = "mass_balance" if use_mass_balance else "concentration"

            # Endpoint volumes before/after withdrawal: biological change must
            # exclude the material removed with the sample. Concentrations do
            # not change in a well-mixed withdrawal.
            delta_ITVC = np.nan
            if has_vol_global:
                removed1 = rp.get(REMOVED_COL, 0.0)
                removed2 = rc.get(REMOVED_COL, 0.0)
                vol1 = rp[VOL_COL] - (0.0 if volume_after_sampling else removed1)
                vol2 = rc[VOL_COL] + (removed2 if volume_after_sampling else 0.0)
                if pd.notna(vol1) and pd.notna(vol2) and vol1 > 0 and vol2 > 0:
                    delta_ITVC = 0.5 * (v1 * vol1 + v2 * vol2) * dt
                    if delta_ITVC > 0:
                        itvc_cum += delta_ITVC
                        df.at[ic, ITVC_INT] = delta_ITVC
                        df.at[ic, ITVC_CUM] = itvc_cum

            if use_mass_balance:
                # ══════════════════════════════════════════════════════════════
                # VARIABLE VOLUME — mass-balance approach  (PDF §3)
                #
                #   TC    = VCD × V          (total viable cells in reactor)
                #   M_i   = C_i × V          (total mass/moles of metabolite i)
                #   ΔITVC = (TC_1 + TC_2)/2 × Δt
                #   q_i   = ΔM_i / ΔITVC
                # ══════════════════════════════════════════════════════════════
                if any(pd.isna(x) for x in [v1, v2, vol1, vol2]):
                    continue
                if vol1 <= 0 or vol2 <= 0:
                    continue

                # TC = VCD [cells/mL] × V [mL]  →  [cells]
                TC1 = v1 * vol1
                TC2 = v2 * vol2

                # ΔITVC = (TC_1 + TC_2) / 2 × Δt  [cells·h]  (PDF eq. 3.3)
                delta_ITVC = 0.5 * (TC1 + TC2) * dt
                if delta_ITVC <= 0:
                    continue

                # M_i = C_i [g/L or mM] × V [mL] / 1000  →  [g] or [mmol]
                # Dividing by 1000 converts V from mL to L to get SI mass units.
                M_Glc1 = rp["Glc_g_L"] * vol1 / 1000   # [g]
                M_Glc2 = rc["Glc_g_L"] * vol2 / 1000
                M_Lac1 = rp["Lac_g_L"] * vol1 / 1000   # [g]
                M_Lac2 = rc["Lac_g_L"] * vol2 / 1000
                M_Gln1 = rp["Gln_mM"]  * vol1 / 1000   # [mmol]
                M_Gln2 = rc["Gln_mM"]  * vol2 / 1000
                M_Glu1 = rp["Glu_mM"]  * vol1 / 1000   # [mmol]
                M_Glu2 = rc["Glu_mM"]  * vol2 / 1000
                # NaN propagates: if either endpoint lacks rP, qP stays NaN for this interval
                M_rP1 = rp["rP_mg_L"] * vol1 / 1000    # [mg]; NaN if measurement missing
                M_rP2 = rc["rP_mg_L"] * vol2 / 1000

                # q_i = ΔM_i / ΔITVC  with unit conversions to pg/cell/day
                # [g]    / [cells·h] × 10^12 pg/g    × 24 h/day  → pg/cell/day
                # [mg]   / [cells·h] × 10^9  pg/mg   × 24 h/day  → pg/cell/day
                # [mmol] / [cells·h] × 10^9  pmol/mmol           → pmol/cell/h
                qglc_pg = (M_Glc1 - M_Glc2) / delta_ITVC * PG_PER_G  * H_PER_DAY
                qlac_pg = (M_Lac2 - M_Lac1) / delta_ITVC * PG_PER_G  * H_PER_DAY
                qP_pg   = (M_rP2  - M_rP1 ) / delta_ITVC * PG_PER_MG * H_PER_DAY
                qgh     = (M_Gln1 - M_Gln2) / delta_ITVC * MMOL_TO_PMOL
                qguh    = (M_Glu2 - M_Glu1) / delta_ITVC * MMOL_TO_PMOL

                # Y = ΔM_product / ΔM_substrate  (PDF §2.3 extended to masses)
                # The /1000 factors cancel in the ratio.
                glc_consumed = M_Glc1 - M_Glc2
                lac_produced = M_Lac2 - M_Lac1
                gln_consumed = M_Gln1 - M_Gln2
                glu_produced = M_Glu2 - M_Glu1
                delta_cells = TC2 - TC1                    # [cells]
                glc_consumed_mmol = glc_consumed / MW_GLC * 1000.0
                glu_produced_mmol = glu_produced           # [mmol]

            else:
                # ══════════════════════════════════════════════════════════════
                # CONSTANT VOLUME — concentration-based approach  (PDF §2)
                #
                #   ΔIVCD = (VCD_1 + VCD_2)/2 × Δt
                #   q_i   = ΔC_i / ΔIVCD
                #
                # No volume data needed — concentration changes alone are used.
                # ══════════════════════════════════════════════════════════════

                # ΔIVCD = (VCD_1 + VCD_2) / 2 × Δt  [cells/mL · h]  (PDF eq. 2.2)
                if pd.isna(v1) or pd.isna(v2):
                    continue

                delta_IVCD = 0.5 * (v1 + v2) * dt
                if delta_IVCD <= 0:
                    continue

                # Concentration changes — sign convention: positive = consumed/produced
                dGlc = rp["Glc_g_L"] - rc["Glc_g_L"]   # [g/L]   positive = consumed
                dLac = rc["Lac_g_L"] - rp["Lac_g_L"]   # [g/L]   positive = produced
                dGln = rp["Gln_mM"]  - rc["Gln_mM"]    # [mM]    positive = consumed
                dGlu = rc["Glu_mM"]  - rp["Glu_mM"]    # [mM]    positive = produced
                # NaN propagates: if either endpoint lacks rP, qP stays NaN for this interval
                drP  = rc["rP_mg_L"] - rp["rP_mg_L"]   # [mg/L]  positive = produced; NaN if missing

                # q_i = ΔC_i / ΔIVCD  with unit conversions to pg/cell/day
                # VCD is in cells/mL and concentrations are in /L, so the
                # mixed unit [g/L] / [cells/mL · h] carries a mL/L = 1e-3 factor.
                # [g/L]  / [cells/mL · h] × 1e-3 × 10^12 pg/g  × 24 h/day → pg/cell/day
                # [mg/L] / [cells/mL · h] × 1e-3 × 10^9  pg/mg × 24 h/day → pg/cell/day
                # [mM]   / [cells/mL · h] × 1e-3 × 10^9  pmol/mmol        → pmol/cell/h
                qglc_pg = dGlc / delta_IVCD * 1e-3 * PG_PER_G  * H_PER_DAY
                qlac_pg = dLac / delta_IVCD * 1e-3 * PG_PER_G  * H_PER_DAY
                qP_pg   = drP  / delta_IVCD * 1e-3 * PG_PER_MG * H_PER_DAY
                qgh     = dGln / delta_IVCD * 1e-3 * MMOL_TO_PMOL
                qguh    = dGlu / delta_IVCD * 1e-3 * MMOL_TO_PMOL

                # Y = ΔC_product / ΔC_substrate  (PDF §2.3)
                glc_consumed = dGlc
                lac_produced = dLac
                gln_consumed = dGln
                glu_produced = dGlu
                delta_cells = (v2 - v1) * 1000.0          # [cells/L]
                glc_consumed_mmol = dGlc / MW_GLC * 1000.0
                glu_produced_mmol = dGlu                  # [mmol/L]

            # ── Write rates to DataFrame (both scenarios) ─────────────────────
            df.at[ic, QGLC]      = qglc_pg
            df.at[ic, QGLC_PMOL] = qglc_pg / MW_GLC
            df.at[ic, QLAC]      = qlac_pg
            df.at[ic, QLAC_PMOL] = qlac_pg / MW_LAC
            df.at[ic, QP]        = qP_pg
            df.at[ic, QGLN_H]    = qgh
            df.at[ic, QGLN_D]    = qgh * H_PER_DAY
            df.at[ic, QGLU_H]    = qguh
            df.at[ic, QGLU_D]    = qguh * H_PER_DAY

            # Preserve the SFH phase balance independently of interval units.
            # In the initial batch period of fed-batch, ΔC × mean(V) converts
            # the concentration estimate to an equivalent amount; it does not
            # attribute the withdrawn sample to metabolism.
            volume_l = (vol1 + vol2) / 2000 if has_vol_global else 1.0
            amount_factor = volume_l if has_vol_global and not use_mass_balance else 1.0
            for column, value in [(D_GLC, glc_consumed), (D_LAC, lac_produced),
                                  (D_GLN, gln_consumed), (D_GLU, glu_produced),
                                  (D_PRODUCT, M_rP2 - M_rP1 if use_mass_balance else drP),
                                  (D_CELLS, delta_cells)]:
                df.at[ic, column] = value * amount_factor
            df.at[ic, CELL_EXPOSURE] = delta_ITVC if has_vol_global else delta_IVCD * 1000
            df.at[ic, THRESHOLD_VOLUME] = volume_l

            # ── Yields (both scenarios) ───────────────────────────────────────
            glc_limit = min_delta_glucose * (volume_l if use_mass_balance else 1.0)
            gln_limit = min_delta_glutamine * (volume_l if use_mass_balance else 1.0)
            if glc_consumed > glc_limit:
                df.at[ic, Y_LG] = lac_produced / glc_consumed
            if gln_consumed > gln_limit:
                df.at[ic, Y_GQ] = glu_produced / gln_consumed
            if glc_consumed > glc_limit:
                df.at[ic, Y_XG] = delta_cells / glc_consumed_mmol
            if glu_produced_mmol > 0:
                df.at[ic, Y_XE] = delta_cells / glu_produced_mmol

    df[PHASE] = np.where(
        (df["t_hr"] >= exp_start) & (df["t_hr"] <= exp_end),
        PHASE_EXP, PHASE_STAT
    )
    df["in_exp_window"] = (df[INTERVAL_START] >= exp_start) & (df["t_hr"] <= exp_end)
    df.attrs["exp_window_h"] = exp_end - exp_start
    df.attrs["exp_window_start"] = exp_start
    df.attrs["exp_window_end"] = exp_end
    df.attrs["yield_limits"] = {"min_delta_glucose_g_L": min_delta_glucose,
                                "min_delta_glutamine_mM": min_delta_glutamine}
    # Viaja con la tabla, así que cualquier resumen posterior usa el método que
    # eligió quien corrió el análisis, sin tener que pasárselo a mano.
    df.attrs["phase_method"] = _check_phase_method(phase_method)
    return df


def _estimator_labels(phase_method):
    """Names exported with the results; they must describe the method used."""
    if phase_method == PHASE_DURATION:
        return {"phase_method": phase_method, "phase_estimator": "duration_weighted_interval_mean",
                "yield_estimator": "duration_weighted_interval_mean"}
    return {"phase_method": phase_method, "phase_estimator": "integral_balance_SFH",
            "yield_estimator": "ratio_of_paired_totals"}


def _yield_limits(glucose, glutamine):
    limits = tuple(float(v) for v in (glucose, glutamine))
    if any(not math.isfinite(v) or v < 0 for v in limits):
        raise ValueError("Yield consumption thresholds must be finite and ≥ 0.")
    return limits


def _summary_rate_map(df, fluor_set=None):
    rate_map = [(MU, "mu_exp"), (QGLC_PMOL,"qGlc_pmol_exp"),(QLAC_PMOL,"qLac_pmol_exp"),(QP,"qP_exp"),
                (QGLN_D,"qGln_exp"),(QGLU_D,"qGlu_exp"),(QC_SPEC,"qC_exp"),
                (Y_LG,"Y_Lac_Glc_exp"),(Y_GQ,"Y_Glu_Gln_exp"),
                (Y_XG,"Y_cells_Glc_exp"),(Y_XE,"Y_cells_Glu_exp")]
    rate_map += [(rc, f"d{lbl}_dt_exp") for _, rc, lbl in _active_fluor(df, fluor_set)]
    return rate_map


def _summarise_window(df, start, end, fluor_set=None, phase_method=None):
    """One estimate per culture and parameter, by the chosen phase method.

    Only complete biological intervals are included. A phase name labels the
    selected window; it does not change which observations fall inside it.

    Two methods, selected by the user:

    • integral (default, SFH convention)
        Each rate is its own measured balance over the matching cell exposure,
        and each yield is a ratio of paired totals. This is the only method
        that closes the balance: multiplying the phase rate by the phase cell
        exposure returns the substrate actually consumed. On the SFH fed-batch
        dataset the closure error is 0.000000 %.

    • duration_weighted (Clonalyzer up to December 2026)
        Every parameter is the mean of its interval values, weighted by
        interval duration. Simple and symmetric across parameters, but it
        weights a one-day interval like a three-day one with three times the
        cells, so it does not reproduce the consumed substrate. On the same
        dataset the closure error reaches 7.56 %.

    The difference is not a fed-batch effect. It appears whenever cell exposure
    per hour changes between intervals, which happens in any growing culture:
    measured on the SFH data it reaches 10.2 % in batch mode and 16.4 % in
    fed-batch mode. The selector is therefore offered in both modes.

    μ and the fluorescence derivatives are duration-weighted under BOTH
    methods. They are not balances over a consumed quantity, so there is no
    integral form of them to choose.
    """
    phase_method = _check_phase_method(
        phase_method if phase_method is not None
        else df.attrs.get("phase_method", DEFAULT_PHASE_METHOD))
    if not (math.isfinite(start) and math.isfinite(end) and 0 <= start < end):
        raise ValueError("The window requires 0 ≤ start < end, in hours.")
    selected = df[(df[INTERVAL_START] >= start) & (df["t_hr"] <= end)
                  & (df[INTERVAL_DT] > 0) & ~df[FEED_COL]]
    groups = dict(tuple(selected.groupby(["Clone", "Rep"], sort=False)))
    rate_map = _summary_rate_map(df, fluor_set)
    rate_balances = {QGLC_PMOL: (D_GLC, PG_PER_G / MW_GLC),
                     QLAC_PMOL: (D_LAC, PG_PER_G / MW_LAC),
                     QP: (D_PRODUCT, PG_PER_MG), QGLN_D: (D_GLN, MMOL_TO_PMOL),
                     QGLU_D: (D_GLU, MMOL_TO_PMOL), QC_SPEC: (D_CARBON, 1.0)}
    limits = df.attrs.get("yield_limits", {})
    min_glc = limits.get("min_delta_glucose_g_L", DEFAULT_MIN_GLC)
    min_gln = limits.get("min_delta_glutamine_mM", DEFAULT_MIN_GLN)
    yield_balances = {Y_LG: (D_LAC, D_GLC, min_glc, 1.0),
                      Y_GQ: (D_GLU, D_GLN, min_gln, 1.0),
                      Y_XG: (D_CELLS, D_GLC, min_glc, MW_GLC / 1000),
                      Y_XE: (D_CELLS, D_GLU, 0.0, 1.0)}

    records = []
    for (clone, rep), culture in df.groupby(["Clone","Rep"], sort=False):
        grp = groups.get((clone, rep), selected.iloc[:0])
        basis = culture[BALANCE_BASIS].iloc[0]
        row = {"Clone": clone, "Rep": rep, "window_start_hr": start, "window_end_hr": end,
               BALANCE_BASIS: basis,
               "phase_cell_integral_units": "cells*h" if basis == "amount" else "cells*h/L"}
        for col, _ in rate_map:
            if col in grp.columns:
                row[col] = np.nan
                exposure_valid = np.isfinite(grp[CELL_EXPOSURE]) & (grp[CELL_EXPOSURE] > 0)
                if phase_method == PHASE_DURATION:
                    # El método clásico: el promedio de los valores de
                    # intervalo, pesado por su duración, igual para todos los
                    # parámetros. Es la rama `else` de abajo, y se toma antes
                    # que las otras dos para no repetirla.
                    valid = np.isfinite(grp[col])
                    row[col] = (np.average(grp.loc[valid, col], weights=grp.loc[valid, INTERVAL_DT])
                                if valid.any() else np.nan)
                    row[f"{col}_estimator"] = "duration_weighted"
                elif col in rate_balances:
                    delta, scale = rate_balances[col]
                    valid = exposure_valid & np.isfinite(grp[delta]) & np.isfinite(grp[col])
                    total = float(grp.loc[valid, delta].sum()) if valid.any() else np.nan
                    integral = float(grp.loc[valid, CELL_EXPOSURE].sum()) if valid.any() else np.nan
                    row[col] = total / integral * scale * H_PER_DAY if valid.any() else np.nan
                    row[f"{col}_balance_total"] = total
                    row[f"{col}_cell_integral"] = integral
                    row[f"{col}_estimator"] = "integral_ratio"
                elif col in yield_balances:
                    numerator, denominator, minimum, scale = yield_balances[col]
                    valid = exposure_valid & np.isfinite(grp[numerator]) & np.isfinite(grp[denominator])
                    num = float(grp.loc[valid, numerator].sum()) if valid.any() else np.nan
                    den = float(grp.loc[valid, denominator].sum()) if valid.any() else np.nan
                    # SFH convention: minimum × phase mean volume × number
                    # of paired intervals. This is a conservative screening
                    # rule, not an instrument uncertainty propagation model.
                    mean_volume = grp.loc[exposure_valid, THRESHOLD_VOLUME].mean()
                    threshold = minimum * mean_volume * int(valid.sum()) if valid.any() else np.nan
                    row[col] = num / den * scale if den > threshold else np.nan
                    row[f"{col}_numerator_total"] = num
                    row[f"{col}_denominator_total"] = den
                    row[f"{col}_denominator_threshold"] = threshold
                    row[f"{col}_estimator"] = "ratio_of_totals"
                else:
                    valid = np.isfinite(grp[col])
                    row[col] = (np.average(grp.loc[valid, col], weights=grp.loc[valid, INTERVAL_DT])
                                if valid.any() else np.nan)
                    row[f"{col}_estimator"] = "duration_weighted"
                row[f"{col}_n_intervals"] = int(valid.sum())
                row[f"{col}_coverage_h"] = float(grp.loc[valid, INTERVAL_DT].sum())
        records.append(row)
    return pd.DataFrame(records)


def _legacy_summary(summary, df, fluor_set=None):
    rename = {}
    for col, key in _summary_rate_map(df, fluor_set):
        for suffix in ["", "_n_intervals", "_coverage_h", "_balance_total", "_cell_integral",
                       "_numerator_total", "_denominator_total", "_denominator_threshold", "_estimator"]:
            rename[col + suffix] = key + suffix
    result = summary.rename(columns=rename).copy()
    result["exp_window_h"] = result["window_end_hr"] - result["window_start_hr"]
    return result


def _summarise(df: pd.DataFrame, fluor_set=None) -> pd.DataFrame:
    summary = _summarise_window(df, df.attrs["exp_window_start"],
                                df.attrs["exp_window_end"], fluor_set)
    return _legacy_summary(summary, df, fluor_set)


def _add_carbon_metrics(df: pd.DataFrame) -> pd.DataFrame:
    """Carbon from the measured glucose, glutamine and lactate components.

    Missing components remain missing. Cumulative uptake uses the same specific
    rates and cell integral as the kinetic calculation, including withdrawal
    correction; it cannot count feed or sampling as consumption.
    """
    df = df.copy()
    sources = [("Glc_g_L", QGLC_PMOL, C_GLC, MW_GLC),
               ("Gln_mM", QGLN_D, C_GLN, 1000.0),
               ("Lac_g_L", QLAC_PMOL, C_LAC, MW_LAC)]
    sources = [s for s in sources if df[s[0]].notna().any()]
    df[QC_SPEC] = np.nan
    df[D_CARBON] = np.nan
    df[C_CUM] = np.nan
    df[C_TOTAL] = np.nan
    if not sources:
        return df
    components = []
    for _, rate, carbon, _ in sources:
        q = df[rate]
        components.append(carbon * ((-q).clip(lower=0) if rate == QLAC_PMOL else q))
    df[QC_SPEC] = pd.concat(components, axis=1).sum(axis=1, min_count=len(components))
    balance_columns = {QGLC_PMOL: (D_GLC, PG_PER_G / MW_GLC),
                       QGLN_D: (D_GLN, MMOL_TO_PMOL),
                       QLAC_PMOL: (D_LAC, PG_PER_G / MW_LAC)}
    balance_components = []
    for _, rate, carbon, _ in sources:
        delta, scale = balance_columns[rate]
        amount = df[delta] * scale
        balance_components.append(carbon * ((-amount).clip(lower=0) if rate == QLAC_PMOL else amount))
    df[D_CARBON] = pd.concat(balance_components, axis=1).sum(axis=1, min_count=len(sources))
    if VOL_COL not in df:
        return df
    amounts = [carbon * df[col] * df[VOL_COL] / 1000.0 / mw
               for col, _, carbon, mw in sources]
    df[C_TOTAL] = pd.concat(amounts, axis=1).sum(axis=1, min_count=len(amounts))
    if ITVC_INT not in df:
        return df
    uptake = []
    for _, rate, carbon, _ in sources:
        q = -df[rate] if rate == QLAC_PMOL else df[rate]
        uptake.append(carbon * q.clip(lower=0))
    q_uptake = pd.concat(uptake, axis=1).sum(axis=1, min_count=len(uptake))
    interval_carbon = q_uptake * df[ITVC_INT] / H_PER_DAY / 1e12
    for _, grp in df.groupby(["Clone", "Rep"], sort=False):
        values = interval_carbon.loc[grp.index]
        cumulative = values.fillna(0).cumsum()
        # Event rows carry the previous total; missing biological intervals
        # are visibly unknown rather than suggesting a measured zero uptake.
        missing = grp[INTERVAL_DT].notna() & values.isna()
        df.loc[grp.index, C_CUM] = cumulative.mask(missing.cummax())
    return df


# ── Plotly chart data builders ──────────────────────────────────────────────────

def _add_measured_ivcd(df):
    """A separate descriptive integral over measured pre-feed endpoints."""
    df[IVCD_MEASURED] = np.nan
    measured = df.loc[~df[FEED_COL]]
    for _, group in measured.groupby(["Clone", "Rep"], sort=False):
        group = group.sort_values("t_hr")
        areas = (group.VCD + group.VCD.shift()) / 2 * group.t_hr.diff()
        if len(areas):
            areas.iloc[0] = 0.0
        df.loc[group.index, IVCD_MEASURED] = areas.cumsum(skipna=False)
    return df


def _style_plot(spec):
    """Apply the SFH drawing style without changing data or axis ranges.

    All builders share this function, including regenerated and custom plots.
    The returned specs also drive PNG, ZIP and PDF exports.
    """
    layout = spec["layout"]
    is_heatmap = any(trace.get("type") == "heatmap" for trace in spec["traces"])
    has_bars = any(trace.get("type") == "bar" for trace in spec["traces"])
    layout["font"] = {"family": PLOT_FONT, "size": 14, "color": "#000000"}
    layout["paper_bgcolor"] = "white"
    relative = layout.get("meta", {}).get("window", {}).get("kind") == "relative_heatmap"
    layout["plot_bgcolor"] = "#eeeeee" if is_heatmap and not relative else "white"
    title = layout.get("title")
    if title:
        title = {"text": title} if isinstance(title, str) else title
        title["font"] = {"family": PLOT_FONT, "size": 16, "color": "#000000", "weight": 700}
        title.update(x=.5, xanchor="center")
        layout["title"] = title
    for name, axis in layout.items():
        if not (name.startswith(("xaxis", "yaxis")) and isinstance(axis, dict)):
            continue
        axis.update(showgrid=False, showline=not is_heatmap, linecolor="#000000",
                    linewidth=1.4, mirror=False, ticks="" if is_heatmap else "outside",
                    tickcolor="#000000", tickwidth=1.4, ticklen=5,
                    tickfont={"family": PLOT_FONT, "size": 13, "color": "#000000"},
                    automargin=True)
        axis.pop("gridcolor", None)
        axis_title = axis.get("title")
        if axis_title:
            axis_title = {"text": axis_title} if isinstance(axis_title, str) else axis_title
            axis_title["font"] = {"family": PLOT_FONT, "size": 15, "color": "#000000"}
            axis_title.setdefault("standoff", 10)
            axis["title"] = axis_title
        axis.pop("titlefont", None)
    if not is_heatmap:
        legend = layout.setdefault("legend", {})
        legend.update(title={"text": ""}, orientation="h", x=.5, xanchor="center",
                      y=1.03, yanchor="bottom", bgcolor="rgba(0,0,0,0)", borderwidth=0,
                      font={"family": PLOT_FONT, "size": 12, "color": "#000000"})
        margin = layout.setdefault("margin", {})
        if layout.get("showlegend", True):
            margin["t"] = max(margin.get("t", 20), 70 if title else 55)
    for annotation in layout.get("annotations", []):
        annotation.setdefault("font", {})["family"] = PLOT_FONT
    for trace in spec["traces"]:
        kind = trace.get("type", "scatter")
        if kind == "heatmap":
            trace["colorscale"] = [[0, "#2166ac"], [.25, "#92c5de"], [.5, "#efefef"],
                                   [.75, "#f4a582"], [1, "#b2182b"]]
            trace["colorbar"] = {**trace.get("colorbar", {}), "outlinewidth": 0,
                                 "tickfont": {"family": PLOT_FONT, "size": 12, "color": "#000000"}}
            trace["textfont"] = {**trace.get("textfont", {}), "family": PLOT_FONT}
            continue
        marker = trace.setdefault("marker", {})
        if kind == "bar":
            marker["line"] = {"color": "#000000", "width": 1.4}
            trace["width"] = .7
        elif "markers" in trace.get("mode", ""):
            is_open = "open" in marker.get("symbol", "")
            marker.update(size=5.5 if is_open else 7,
                          line={"color": marker.get("color", "#000000") if is_open else "#000000",
                                "width": 1.2})
            if has_bars:
                marker.update(color="white", size=7, symbol="circle")
                marker["line"] = {"color": "#000000", "width": 1.3}
        if "lines" in trace.get("mode", ""):
            trace.setdefault("line", {})["width"] = 1.8
        if "error_y" in trace:
            trace["error_y"].update(color="#000000", thickness=1.25, width=4)
    return spec

def _ts_layout(ylabel, ylim=None, hovermode="closest"):
    """Shared layout for time-series charts (scatter & lines)."""
    layout = {
        "plot_bgcolor":  "white",
        "paper_bgcolor": "white",
        "font":   {"size": 12},
        "height": 380,
        "margin": {"t": 20, "r": 20, "b": 55, "l": 65},
        "xaxis": {
            "title":     "Culture time (h)",
            "autorange": True,
            "showgrid":  True,
            "gridcolor": "#e5e5e5",
            "zeroline":  False,
        },
        "yaxis": {
            "title":     ylabel,
            "showgrid":  True,
            "gridcolor": "#e5e5e5",
            "zeroline":  False,
        },
        "legend":    {"title": {"text": "Clone"}},
        "hovermode": hovermode,
    }
    if ylim is not None:
        layout["yaxis"]["range"] = list(ylim)
    return layout


def _scatter_data(df, clones, pal, fluor_set=None, show_postfeed=True):
    """Pre-feed as solid circles, post-feed as open circles; one chart per spec.

    show_postfeed=False suppresses all post-feed circles (batch mode).
    Fluorescence post-feed points are displayed only when actually measured.
    """
    out = {}
    pre  = df[~df[FEED_COL]]
    post = df[df[FEED_COL]] if show_postfeed else pd.DataFrame()
    for section_title, specs in TS_GROUPS:
        group = {}
        for col, ylabel, fname, ylim in specs:
            if col == IVCD_CUM and _state.get("ivcd_basis") == "measured":
                col = IVCD_MEASURED
                ylabel = "IVCD, measured samples (cells·h/mL)"
            if col not in df.columns or df[col].isna().all():
                continue
            # Skip fluorescence columns for deselected channels
            if fluor_set is not None and col in FLUOR_COL_TO_LABEL:
                if FLUOR_COL_TO_LABEL[col] not in fluor_set:
                    continue
            traces = []
            for c in clones:
                # Pre-feed: solid filled circles
                sub_pre = pre[pre["Clone"] == c].dropna(subset=[col])
                if not sub_pre.empty:
                    traces.append({
                        "x":    _to_list(sub_pre["t_hr"]),
                        "y":    _to_list(sub_pre[col]),
                        "customdata": sub_pre["Rep"].astype(str).tolist(),
                        "name": str(c),
                        "mode": "markers",
                        "type": "scatter",
                        "marker": {"color": pal[c], "size": 8, "opacity": 1.0},
                        "meta": {"clone": c},
                        "legendgroup": str(c),
                        "showlegend":  True,
                        "hovertemplate": (
                            f"<b>{c}</b><br>"
                            f"t: %{{x}} h<br>"
                            "Rep: %{customdata}<br>"
                            f"{ylabel}: %{{y:.4g}}"
                            "<extra></extra>"
                        ),
                    })

                # Show measured post-feed values as open circles.
                if not post.empty:
                    sub_post = post[post["Clone"] == c].dropna(subset=[col])
                    if not sub_post.empty:
                        traces.append({
                            "x":    _to_list(sub_post["t_hr"]),
                            "y":    _to_list(sub_post[col]),
                            "customdata": sub_post["Rep"].astype(str).tolist(),
                            "name": f"{c} (post-feed)",
                            "mode": "markers",
                            "type": "scatter",
                            "marker": {
                                "color":   pal[c],
                                "size":    8,
                                "symbol":  "circle-open",
                                "opacity": 1.0,
                            },
                            "meta": {"clone": c},
                            "legendgroup": str(c),
                            "showlegend":  False,
                            "hovertemplate": (
                                f"<b>{c} (post-feed)</b><br>"
                                f"t: %{{x}} h<br>"
                                "Rep: %{customdata}<br>"
                                f"{ylabel}: %{{y:.4g}}"
                                "<extra></extra>"
                            ),
                        })

            if traces:
                group[fname] = _style_plot({"traces": traces, "layout": _ts_layout(ylabel, ylim)})
        if group:
            out[f"__section__{section_title}"] = None
            out.update(group)
    return out


def _lines_data(df, clones, pal, fluor_set=None, show_postfeed=True):
    """Mean ± SD line per clone (pre-feed only); post-feed rows overlaid as open-circle dots.

    show_postfeed=False suppresses all post-feed overlays (batch mode).
    Fluorescence post-feed points are displayed only when actually measured.
    """
    out = {}
    pre  = df[~df[FEED_COL]]
    post = df[df[FEED_COL]] if show_postfeed else pd.DataFrame()
    for section_title, specs in TS_GROUPS:
      group = {}
      for col, ylabel, fname, ylim in specs:
        if col == IVCD_CUM and _state.get("ivcd_basis") == "measured":
            col = IVCD_MEASURED
            ylabel = "IVCD, measured samples (cells·h/mL)"
        if col not in df.columns or df[col].isna().all():
            continue
        # Skip fluorescence columns for deselected channels
        if fluor_set is not None and col in FLUOR_COL_TO_LABEL:
            if FLUOR_COL_TO_LABEL[col] not in fluor_set:
                continue
        s = (pre.groupby(["Clone","t_hr"])[col]
             .agg(mean="mean", std="std", count="count").reset_index())
        traces = []
        for c in clones:
            sub = s[s["Clone"] == c].sort_values("t_hr")
            if not sub.empty:
                traces.append({
                    "x":    _to_list(sub["t_hr"]),
                    "y":    _to_list(sub["mean"]),
                    "customdata": sub["count"].astype(int).tolist(),
                    "error_y": {
                        "type":      "data",
                        "array":     [_std0(v) for v in sub["std"].tolist()],
                        "visible":   True,
                        "thickness": 1.5,
                        "width":     4,
                    },
                    "name":        str(c),
                    "mode":        "lines+markers",
                    "type":        "scatter",
                    "line":        {"color": pal[c], "width": 1.8},
                    "marker":      {"color": pal[c], "size": 6},
                    "connectgaps": False,
                    "meta": {"clone": c},
                    "legendgroup": str(c),
                    "showlegend":  True,
                    "hovertemplate": (
                        f"<b>{c}</b><br>"
                        f"t: %{{x}} h<br>"
                        f"Mean: %{{y:.4g}}<br>n: %{{customdata}}"
                        "<extra></extra>"
                    ),
                })

            # Individual measured post-feed values, same clone color.
            if not post.empty:
                post_c = post[post["Clone"] == c].dropna(subset=[col])
                if not post_c.empty:
                    traces.append({
                        "x":    _to_list(post_c["t_hr"]),
                        "y":    _to_list(post_c[col]),
                        "name": f"{c} (post-feed)",
                        "mode": "markers",
                        "type": "scatter",
                        "marker": {
                            "color":   pal[c],
                            "size":    8,
                            "symbol":  "circle-open",
                            "opacity": 1.0,
                        },
                        "meta": {"clone": c},
                        "legendgroup": str(c),
                        "showlegend":  False,
                        "hovertemplate": (
                            f"<b>{c} (post-feed)</b><br>"
                            f"t: %{{x}} h<br>"
                            f"{ylabel}: %{{y:.4g}}"
                            "<extra></extra>"
                        ),
                    })

        if traces:
            group[fname] = _style_plot({"traces": traces, "layout": _ts_layout(ylabel, ylim, "x unified")})
      if group:
          out[f"__section__{section_title}"] = None
          out.update(group)
    return out


def _bars_data(summary, clones, pal, fluor_set=None):
    """Bar (mean ± SD) + replicate scatter overlay, grouped with section headers."""
    out = {}
    for section_title, specs in BAR_GROUPS:
      group = {}
      for col, ylabel, fname in specs:
        if col not in summary.columns or summary[col].isna().all():
            continue
        agg = (summary.groupby("Clone")[col]
               .agg(mean="mean", std="std").reindex(clones))
        traces = []
        for c in clones:
            if c not in agg.index:
                continue
            mean_val = _v(float(agg.loc[c, "mean"]))
            std_val  = _std0(agg.loc[c, "std"])
            rep_vals = [_v(v) for v in
                        summary.loc[summary["Clone"] == c, col].dropna().tolist()]

            traces.append({
                "type": "bar",
                "x":    [str(c)],
                "y":    [mean_val],
                "error_y": {
                    "type":      "data",
                    "array":     [std_val],
                    "visible":   True,
                    "thickness": 1.5,
                    "width":     6,
                },
                "name":        str(c),
                "marker":      {"color": pal[c], "opacity": 1.0},
                "showlegend":  True,
                "meta": {"clone": c},
                "legendgroup": str(c),
                "hovertemplate": (
                    f"<b>{c}</b><br>Mean: %{{y:.4g}}<extra></extra>"
                ),
            })
            if rep_vals:
                traces.append({
                    "type": "scatter",
                    "x":    [str(c)] * len(rep_vals),
                    "y":    rep_vals,
                    "mode": "markers",
                    "name": str(c),
                    "marker": {
                        "color": pal[c],
                        "size":  9,
                        "line":  {"color": "white", "width": 1.5},
                    },
                    "showlegend":  False,
                    "meta": {"clone": c},
                    "legendgroup": str(c),
                    "hovertemplate": (
                        f"<b>{c}</b><br>Replicate: %{{y:.4g}}<extra></extra>"
                    ),
                })
        if not traces:
            continue
        layout = {
            "plot_bgcolor":  "white",
            "paper_bgcolor": "white",
            "font":   {"size": 12},
            "height": 380,
            "margin": {"t": 20, "r": 20, "b": 55, "l": 65},
            "xaxis": {
                "title":         "Clone",
                "type":          "category",
                "categoryorder": "array",
                "categoryarray": [str(c) for c in clones],
                "showgrid":      False,
            },
            "yaxis": {
                "title":     ylabel,
                "showgrid":  True,
                "gridcolor": "#e5e5e5",
                "zeroline":  False,
            },
            "barmode": "group",
            "legend":  {"title": {"text": "Clone"}},
        }
        # Count partial as well as completely missing coverage.
        coverage_col = f"{col}_coverage_h"
        incomplete = (summary[coverage_col] < summary["exp_window_h"]
                      if coverage_col in summary else summary[col].isna())
        if incomplete.any():
            n_miss = int(incomplete.sum())
            n_tot  = len(summary)
            layout["margin"]["b"] = 72   # extra bottom room for the note
            layout["annotations"] = [{
                "text":     f"⚠ {n_miss}/{n_tot} rep(s) with incomplete coverage in exp. window",
                "xref":     "paper", "yref":     "paper",
                "x": 0.0,  "y": -0.18,
                "xanchor": "left", "yanchor": "top",
                "showarrow": False,
                "font":     {"size": 9, "color": "#b45309"},
            }]
        group[fname] = _style_plot({"traces": traces, "layout": layout})
      if group:
          out[f"__section__{section_title}"] = None
          out.update(group)
    return out


def _make_corr_data(df, xcol, ycol, xlabel, ylabel, clones, pal):
    """Scatter + regression line per clone × phase. Returns {traces, layout} or None."""
    if PHASE not in df.columns:
        return None
    sub = df.loc[~df[FEED_COL], list(dict.fromkeys([xcol, ycol, "Clone", PHASE]))].dropna()
    if sub.empty:
        return None

    traces = []
    for clone in clones:
        for phase, (symbol, dash, short) in _PHASE_STYLE.items():
            cd = sub[(sub["Clone"] == clone) & (sub[PHASE] == phase)]
            if cd.empty:
                continue
            grp_key = f"{clone}_{phase}"

            traces.append({
                "x":    _to_list(cd[xcol]),
                "y":    _to_list(cd[ycol]),
                "name": f"{clone} – {short}",
                "mode": "markers",
                "type": "scatter",
                "marker": {
                    "color":  pal[clone],
                    "symbol": symbol,
                    "size":   8,
                    "opacity": 1.0,
                },
                "meta": {"clone": clone},
                "legendgroup": grp_key,
                "showlegend":  True,
                "hovertemplate": (
                    f"<b>{clone} ({short})</b><br>"
                    f"{xlabel}: %{{x:.4g}}<br>"
                    f"{ylabel}: %{{y:.4g}}"
                    "<extra></extra>"
                ),
            })
            if len(cd) >= 3 and cd[xcol].nunique() > 1:
                sl, ic_r, r, _, _ = stats.linregress(cd[xcol], cd[ycol])
                x_fit = [float(cd[xcol].min()), float(cd[xcol].max())]
                y_fit = [float(sl * x + ic_r) for x in x_fit]
                traces.append({
                    "x":    x_fit,
                    "y":    y_fit,
                    "name": f"R²={r**2:.2f} ({clone}/{short})",
                    "mode": "lines",
                    "type": "scatter",
                    "line": {"color": pal[clone], "dash": dash, "width": 1.8},
                    "meta": {"clone": clone},
                    "legendgroup": grp_key,
                    "showlegend":  True,
                    "hoverinfo":   "skip",
                })

    if not traces:
        return None

    layout = {
        "plot_bgcolor":  "white",
        "paper_bgcolor": "white",
        "font":   {"size": 12},
        "height": 400,
        "margin": {"t": 20, "r": 20, "b": 55, "l": 65},
        "xaxis": {
            "title":     xlabel,
            "showgrid":  True,
            "gridcolor": "#e5e5e5",
            "zeroline":  False,
        },
        "yaxis": {
            "title":     ylabel,
            "showgrid":  True,
            "gridcolor": "#e5e5e5",
            "zeroline":  False,
        },
        "legend": {
            "title": {"text": "Clone – Phase"},
            "font":  {"size": 10},
        },
    }
    return _style_plot({"traces": traces, "layout": layout})


def _correlations_data(df, clones, pal):
    out = {}
    for xcol, ycol, xlabel, ylabel, fname in CORR_SPECS:
        if xcol not in df.columns or ycol not in df.columns:
            continue
        result = _make_corr_data(df, xcol, ycol, xlabel, ylabel, clones, pal)
        if result:
            out[fname] = result
    return out


# ── Analysis state (persists for custom correlations) ──────────────────────────
_state = {}


def make_custom_correlation(xcol, ycol):
    """
    Generate a single custom correlation plot using the last loaded dataset.
    Called from JavaScript after run_analysis has been executed.
    Returns a {traces, layout} dict or None if insufficient data.
    """
    if not _state:
        raise RuntimeError("No analysis loaded. Run run_analysis() first.")
    label_map = {col: label for label, col in CUSTOM_CORR_COLS}
    xlabel = label_map.get(xcol, xcol)
    ylabel = label_map.get(ycol, ycol)
    return _make_corr_data(
        _state["df"], xcol, ycol, xlabel, ylabel,
        _state["clones"], _state["pal"],
    )


def make_multi_axis_timeseries(clone, cols_json, ranges_json="[]"):
    """
    Build a time-series chart for one clone or all clones with 2 or 3 selected
    variables, each variable mapped to its own Y axis and sharing culture time
    as X.

    cols_json   : JSON array of 2-3 dataframe column names
    ranges_json : JSON array of [min,max] pairs; use null for omitted bounds
    """
    if not _state:
        raise RuntimeError("No analysis loaded. Run run_analysis() first.")

    selected = [str(c) for c in json.loads(str(cols_json)) if str(c).strip()]
    if len(selected) < 2:
        return None
    selected = selected[:3]

    label_map = {col: label for label, col in CUSTOM_CORR_COLS}
    df = _state["df"]
    target_clones = _state["clones"] if clone == "__all__" else [clone]
    sub = df[(df["Clone"].isin(target_clones)) & (~df[FEED_COL])].copy()
    if sub.empty:
        return None

    valid_cols = [c for c in selected if c in sub.columns and not sub[c].isna().all()]
    if len(valid_cols) < 2:
        return None

    parsed_ranges = json.loads(str(ranges_json)) if ranges_json else []
    while len(parsed_ranges) < len(valid_cols):
        parsed_ranges.append([None, None])

    variable_colors = ["#0072B2", "#D55E00", "#107F80"]
    axis_ids = ["y", "y2", "y3"]
    dash_styles = ["solid", "dash", "dot", "dashdot"]
    marker_symbols = ["circle", "square", "diamond", "triangle-up", "x"]
    traces = []

    for clone_i, clone_name in enumerate(target_clones):
        clone_sub = sub[sub["Clone"] == clone_name]
        if clone_sub.empty:
            continue
        agg = (
            clone_sub.groupby("t_hr")[valid_cols]
            .agg(["mean", "std"])
            .reset_index()
        )

        for i, col in enumerate(valid_cols):
            mean_key = (col, "mean")
            std_key = (col, "std")
            if mean_key not in agg.columns:
                continue

            color = variable_colors[i % len(variable_colors)]
            label = label_map.get(col, col)
            name = label if len(target_clones) == 1 else f"{clone_name} · {label}"
            traces.append({
                "x": _to_list(agg[("t_hr", "")] if ("t_hr", "") in agg.columns else agg["t_hr"]),
                "y": _to_list(agg[mean_key]),
                "error_y": {
                    "type": "data",
                    "array": [_std0(v) for v in agg[std_key].tolist()],
                    "visible": True,
                    "thickness": 1.2,
                    "width": 4,
                },
                "name": name,
                "meta": {"clone": clone_name},
                "mode": "lines+markers",
                "type": "scatter",
                "line": {
                    "color": color,
                    "width": 2.1,
                    "dash": dash_styles[clone_i % len(dash_styles)],
                },
                "marker": {
                    "color": color,
                    "size": 6,
                    "symbol": marker_symbols[clone_i % len(marker_symbols)],
                },
                "connectgaps": False,
                "yaxis": axis_ids[i],
                "hovertemplate": (
                    f"<b>{clone_name}</b><br>"
                    f"t: %{{x}} h<br>"
                    f"{label}: %{{y:.4g}}"
                    "<extra></extra>"
                ),
            })

    if len(traces) < 2:
        return None

    n_axes = len(valid_cols)
    if n_axes == 2:
        x_domain = [0.0, 0.82]
        right_positions = [0.88]
        right_margin = 120
    else:
        x_domain = [0.0, 0.72]
        right_positions = [0.82, 0.92]
        right_margin = 170

    layout = {
        "plot_bgcolor": "white",
        "paper_bgcolor": "white",
        "font": {"size": 12},
        "height": 460,
        "margin": {"t": 28, "r": right_margin, "b": 115, "l": 90},
        "xaxis": {
            "title": "Culture time (h)",
            "autorange": True,
            "domain": x_domain,
            "showgrid": True,
            "gridcolor": "#e5e5e5",
            "zeroline": False,
        },
        "legend": {
            "title": {"text": "Series"},
            "orientation": "h",
            "x": 0.0,
            "y": -0.24,
            "xanchor": "left",
            "yanchor": "top",
            "font": {"size": 10},
        },
        "hovermode": "x unified",
    }

    for i, col in enumerate(valid_cols):
        label = label_map.get(col, col)
        color = variable_colors[i % len(variable_colors)]
        axis_cfg = {
            "title": {"text": label, "font": {"color": color}},
            "tickfont": {"color": color},
            "titlefont": {"color": color},
            "title_standoff": 8,
            "automargin": True,
            "showgrid": i == 0,
            "gridcolor": "#e5e5e5",
            "zeroline": False,
        }
        lo, hi = parsed_ranges[i] if i < len(parsed_ranges) else [None, None]
        if any(v is not None and (not isinstance(v, (int, float)) or not math.isfinite(v))
               for v in [lo, hi]):
            raise ValueError("Axis limits must be finite numbers.")
        if lo is not None and hi is not None and lo >= hi:
            raise ValueError("The axis minimum must be less than the maximum.")
        if lo is not None or hi is not None:
            axis_cfg["range"] = [lo, hi]

        if i == 0:
            layout["yaxis"] = axis_cfg
        elif i == 1:
            axis_cfg.update({
                "overlaying": "y",
                "side": "right",
                "anchor": "free",
                "position": right_positions[0],
            })
            layout["yaxis2"] = axis_cfg
        else:
            axis_cfg.update({
                "overlaying": "y",
                "side": "right",
                "anchor": "free",
                "position": right_positions[1],
            })
            layout["yaxis3"] = axis_cfg

    return _style_plot({"traces": traces, "layout": layout})


# ── Window comparisons and Z-score heatmap ─────────────────────────────────────

def _window_metrics(df, fluor_set=None):
    by_key = {key: col for col, key in _summary_rate_map(df, fluor_set)}
    return [(by_key[key], label.replace(" exp", ""), fname)
            for _, specs in BAR_GROUPS for key, label, fname in specs
            if key in by_key and by_key[key] in df]


def _holm_adjust(pvalues):
    """Holm step-down FWER correction; untestable planned tests count as p=1.

    Keep their output missing, so an untestable comparison cannot become a
    statement of no difference. Family size includes all planned comparisons.
    """
    values = np.array([1.0 if p is None else p for p in pvalues], dtype=float)
    order = np.argsort(values, kind="stable")
    adjusted = np.empty(len(values))
    ceiling = 0.0
    for rank, index in enumerate(order):
        ceiling = max(ceiling, (len(values) - rank) * values[index])
        adjusted[index] = min(1.0, ceiling)
    return [None if p is None else float(adjusted[i]) for i, p in enumerate(pvalues)]


def _control_comparisons(summary, metrics, clones, control, alpha, family, test_method="welch_holm"):
    """Compare independent cultures with the explicitly selected test."""
    if test_method not in {"welch_holm", "anova_tukey"}:
        raise ValueError("Unknown comparison method.")
    rows = []
    for metric, label, _ in metrics:
        groups = [summary.loc[summary.Clone == clone, metric].dropna().to_numpy(dtype=float)
                  for clone in clones]
        reference = groups[clones.index(control)]
        tukey, anova_p = None, None
        if test_method == "anova_tukey" and all(len(g) >= 2 for g in groups) and len(groups) >= 2:
            with python_warnings.catch_warnings():
                python_warnings.simplefilter("ignore", RuntimeWarning)
                tukey = stats.tukey_hsd(*groups)
                anova_p = _v(stats.f_oneway(*groups).pvalue)
        for index, clone in enumerate(clones):
            if clone == control:
                continue
            values = groups[index]
            row = {"parameter": metric, "label": label, "clone": clone,
                   "control": control, "n_clone": len(values), "n_control": len(reference),
                   "difference": _v(values.mean() - reference.mean()) if len(values) and len(reference) else None,
                   "t_statistic": None, "p_value": None, "p_adjusted": None,
                   "significant": False, "status": "insufficient_replicates"}
            if test_method == "anova_tukey":
                p = _v(tukey.pvalue[index, clones.index(control)]) if tukey is not None else None
                row.update(p_value=p, p_adjusted=p, p_anova=anova_p,
                           status="ok" if p is not None else "undefined_test" if tukey is not None else "insufficient_replicates",
                           significant=p is not None and p < alpha, correction="Tukey HSD",
                           family="all clone pairs within each parameter", family_size=len(clones) * (len(clones) - 1) // 2)
            elif min(len(values), len(reference)) >= 2:
                if np.var(values, ddof=1) == 0 and np.var(reference, ddof=1) == 0:
                    row["status"] = "zero_variance"
                else:
                    with python_warnings.catch_warnings():
                        python_warnings.simplefilter("ignore", RuntimeWarning)
                        test = stats.ttest_ind(values, reference, equal_var=False, alternative="two-sided")
                    row["t_statistic"], row["p_value"] = _v(test.statistic), _v(test.pvalue)
                    row["status"] = "ok" if row["p_value"] is not None else "undefined_test"
            rows.append(row)
    if test_method == "welch_holm":
        families = ([rows] if family == "heatmap" else
                    [[r for r in rows if r["parameter"] == metric] for metric, _, _ in metrics])
        for group in families:
            for row, adjusted in zip(group, _holm_adjust([r["p_value"] for r in group])):
                row.update(p_adjusted=adjusted, significant=adjusted is not None and adjusted < alpha,
                           correction="Holm", family="all displayed parameters and clones" if family == "heatmap" else row["parameter"],
                           family_size=len(group))
    return rows


def _growth_summary(summary, start, end):
    """OLS of log VCD on measured pre-feed samples, one estimate per culture."""
    df = _state["df"]
    measured = df.loc[(~df[FEED_COL]) & df.t_hr.between(start, end) & (df.VCD > 0)]
    for index, row in summary.iterrows():
        group = measured[(measured.Clone == row.Clone) & (measured.Rep == row.Rep)]
        group = group.dropna(subset=["t_hr", "VCD"]).sort_values("t_hr")
        times, values = group.t_hr.to_numpy(dtype=float), np.log(group.VCD.to_numpy(dtype=float))
        slope, r2 = np.nan, np.nan
        if len(times) >= 2 and np.ptp(times) > 0:
            slope, intercept = np.polyfit(times, values, 1)
            total = np.square(values - values.mean()).sum()
            if len(times) >= 3 and total > 0:
                r2 = 1 - np.square(values - (slope * times + intercept)).sum() / total
        summary.loc[index, MU] = slope
        summary.loc[index, f"{MU}_estimator"] = "log_linear_regression"
        summary.loc[index, f"{MU}_r2"] = r2
        summary.loc[index, f"{MU}_n_points"] = len(times)
        summary.loc[index, f"{MU}_coverage_h"] = np.ptp(times) if len(times) >= 2 else 0
        summary.loc[index, f"{MU}_n_intervals"] = max(0, len(times) - 1)
        summary.loc[index, f"{MU}_window_start_h"] = start
        summary.loc[index, f"{MU}_window_end_h"] = end
    return summary


def _window_bars(summary, metrics, comparisons, config):
    df, clones = _state["df"], list(_state["clones"])
    control = config.get("control")
    if control in clones:
        clones = [control] + [clone for clone in clones if clone != control]
    color = (_state.get("control_color", CONTROL_COLOR)
             if control == _state.get("comparison_settings", {}).get("control") else CONTROL_COLOR)
    pal = _control_palette(_state.get("base_pal", _state["pal"]), control, color)
    legacy = _legacy_summary(summary, df, _state.get("fluor_set"))
    plots = _bars_data(legacy, clones, pal, _state.get("fluor_set"))
    by_name = {fname: (metric, label) for metric, label, fname in metrics}
    lookup = {(r["parameter"], r["clone"]): r for r in comparisons}
    phase = "Exponential" if config["phase"] == "exp" else "Stationary"
    out = {}
    for name, spec in plots.items():
        name_out = name if config["phase"] == "exp" else name.replace("_Exp", "_Stat")
        if spec is None:
            out[name_out] = None
            continue
        metric, label = by_name[name]
        layout = spec["layout"]
        layout["yaxis"]["title"] = label
        growth_fit = metric == MU and config.get("growth_method") == "log_linear"
        window_start = config["growth_start"] if growth_fit else config["start"]
        window_end = config["growth_end"] if growth_fit else config["end"]
        layout["title"] = {"text": f"{phase}: {window_start:g} to {window_end:g} h", "font": {"size": 13}}
        layout["margin"]["t"] = 55
        layout["meta"] = {"window": config, "parameter": metric, "clone_axis": True}
        # Numeric centers keep significance labels and scientific-notation-like
        # clone IDs (3E8, 001, ...) on the same finite axis as the bars.
        layout["xaxis"] = {"title": "Clona", "type": "linear", "tickmode": "array",
                           "tickvals": list(range(len(clones))), "ticktext": list(clones),
                           "range": [-.5, len(clones) - .5], "showgrid": False, "zeroline": False}
        layout["barmode"] = "overlay"
        layout["showlegend"] = False
        annotations = layout.setdefault("annotations", [])
        for annotation in annotations:
            annotation["text"] = annotation["text"].replace("exp. window", "selected window")
        upper, lower = [], []
        for trace in spec["traces"]:
            clone = trace["name"]
            position = clones.index(clone)
            trace["x"] = [position] * len(trace["y"])
            trace["meta"] = {"clone": clone}
            trace["showlegend"] = False
            measured = summary[(summary.Clone == clone) & summary[metric].notna()]
            comparison = lookup.get((metric, clone))
            if trace["type"] == "scatter":
                trace["x"] = [position + shift for shift in np.linspace(-.08, .08, len(trace["y"]))]
                trace["customdata"] = [[clone, str(rep)] for rep in measured.Rep]
                trace["hovertemplate"] = "<b>%{customdata[0]}</b><br>Rep: %{customdata[1]}<br>Value: %{y:.4g}<extra></extra>"
                if growth_fit:
                    trace["customdata"] = [[clone, str(row.Rep), _v(row[f"{MU}_r2"]), int(row[f"{MU}_n_points"])]
                                           for _, row in measured.iterrows()]
                    trace["hovertemplate"] = ("<b>%{customdata[0]}</b><br>Rep: %{customdata[1]}<br>µ: %{y:.4g}<br>"
                                              "R²: %{customdata[2]:.4f}<br>Points: %{customdata[3]}<extra></extra>")
                continue
            trace["width"] = .66
            mean = trace["y"][0]
            sd = trace["error_y"]["array"][0]
            ptext = (f"{comparison['p_adjusted']:.4g}" if comparison and comparison["p_adjusted"] is not None
                     else "control" if config["stats_enabled"] and clone == config["control"] else "not tested")
            trace["customdata"] = [[len(measured), ptext, clone]]
            trace["hovertemplate"] = "<b>%{customdata[2]}</b><br>Mean: %{y:.4g}<br>n cultures: %{customdata[0]}<br>p Holm: %{customdata[1]}<extra></extra>"
            if mean is not None:
                upper.append(mean + sd)
                lower.append(mean - sd)
        span = max(upper + [0]) - min(lower + [0])
        padding = 0.08 * (span or 1)
        mark_top = []
        for trace in spec["traces"]:
            if trace["type"] != "bar" or trace["y"][0] is None:
                continue
            comparison = lookup.get((metric, trace["name"]))
            if comparison and comparison["significant"]:
                y = max(0, trace["y"][0] + trace["error_y"]["array"][0]) + padding
                p = comparison["p_adjusted"]
                annotations.append({"x": clones.index(trace["name"]), "y": y, "xref": "x", "yref": "y",
                                    "text": "***" if p < .001 else "**" if p < .01 else "*",
                                    "showarrow": False, "font": {"size": 16, "color": "#222"}})
                mark_top.append(y)
        if mark_top:
            layout["yaxis"]["range"] = [min(lower + [0]) - padding, max(upper + mark_top) + padding]
        if config["stats_enabled"]:
            layout["title"]["text"] += f"<br><sup>{config['test']} vs {config['control']} · α={config['alpha']:g}</sup>"
            layout["margin"]["t"] = 75
        out[name_out] = _style_plot(spec)
    return out


def _window_heatmap(summary, metrics, comparisons, config):
    clones = _state["clones"]
    lookup = {(r["parameter"], r["clone"]): r for r in comparisons}
    z_rows, custom_rows, labels, values_csv, annotations = [], [], [], [], []
    for metric, label, _ in metrics:
        means = summary.groupby("Clone")[metric].mean().reindex(clones)
        valid = means.dropna()
        z = pd.Series(np.nan, index=clones)
        if len(valid) >= 2:
            sd = float(valid.std(ddof=0))
            z.loc[valid.index] = (valid - valid.mean()) / sd if sd > 0 else 0.0
        z_rows.append(_to_list(z))
        labels.append(label)
        custom = []
        for clone in clones:
            n = int(summary.loc[summary.Clone == clone, metric].notna().sum())
            row = lookup.get((metric, clone))
            p = row["p_adjusted"] if row else None
            status = row["status"] if row else "control" if config["stats_enabled"] and clone == config["control"] else "statistics disabled"
            custom.append([_v(means[clone]), n, f"{p:.4g}" if p is not None else "—", status, clone, label])
            values_csv.append({"parameter": metric, "label": label, "clone": clone,
                               "mean": _v(means[clone]), "n_cultures": n, "z_value": _v(z[clone]),
                               "p_adjusted": p, "significant": bool(row and row["significant"]), "status": status})
            if row and row["significant"] and pd.notna(z[clone]):
                annotations.append({"x": clones.index(clone), "y": len(labels) - 1,
                                    "xref": "x", "yref": "y", "text": "●",
                                    "showarrow": False, "xshift": 24, "yshift": 9,
                                    "font": {"size": 9, "color": "#111"}, "bgcolor": "rgba(255,255,255,0.8)", "borderpad": 1})
        custom_rows.append(custom)
    if not metrics:
        return {}, values_csv
    finite_z = [v for row in z_rows for v in row if v is not None]
    bound = max([abs(v) for v in finite_z] + [1.0])
    phase = "Exponential" if config["phase"] == "exp" else "Stationary"
    subtitle = (f" · ● p {config['correction']} < {config['alpha']:g} vs {config['control']}" if config["stats_enabled"] else " · no statistics")
    # Explicit numeric cell centers avoid ambiguous scientific-notation-like
    # clone IDs (e.g. 3E8) and preserve category positions on image exports.
    x_positions, y_positions = list(range(len(clones))), list(range(len(labels)))
    spec = {"traces": [{"type": "heatmap", "x": x_positions, "y": y_positions, "z": z_rows,
                         "customdata": custom_rows, "text": [[f"{z:.2f}" if z is not None else "" for z in row] for row in z_rows],
                         "texttemplate": "%{text}", "textfont": {"size": 12}, "hoverongaps": False,
                         "hovertemplate": "<b>%{customdata[4]}</b><br>%{customdata[5]}<br>Z: %{z:.3f}<br>Mean: %{customdata[0]:.4g}<br>n cultures: %{customdata[1]}<br>p Holm: %{customdata[2]}<br>%{customdata[3]}<extra></extra>",
                         "colorscale": [[0, "#2166ac"], [.5, "#f7f7f7"], [1, "#b2182b"]],
                         "zmin": -bound, "zmax": bound, "zmid": 0, "xgap": 2, "ygap": 2,
                         "colorbar": {"title": "Z"}}],
            "layout": {"title": {"text": f"Z by parameter · {phase}: {config['start']:g}–{config['end']:g} h<br><sup>{subtitle.lstrip(' ·')}</sup>", "font": {"size": 14}},
                       "height": max(400, len(metrics) * 36 + 140), "margin": {"t": 80, "r": 65, "b": 70, "l": 215},
                       "xaxis": {"title": "Clona", "type": "linear", "tickmode": "array", "tickvals": x_positions,
                                 "ticktext": clones, "range": [-.5, len(clones) - .5], "side": "bottom"},
                       "yaxis": {"type": "linear", "tickmode": "array", "tickvals": y_positions,
                                 "ticktext": labels, "range": [len(labels) - .5, -.5]}, "annotations": annotations,
                       "paper_bgcolor": "white", "plot_bgcolor": "#eeeeee", "meta": {"window": config}}}
    return {"Z_heatmap": _style_plot(spec)}, values_csv


def make_relative_heatmap(exp_view, stat_view):
    """Paired phase heatmap of percent change against a selected control."""
    config = dict(exp_view["config"])
    config.update(kind="relative_heatmap", phase="both", mode="relative",
                  exp_window=dict(exp_view["config"]), stat_window=dict(stat_view["config"]))
    control, alpha = config["control"], config["alpha"]
    clones = [clone for clone in _state["clones"] if clone != control]
    labels = [(MU, "µ"), (QGLC_PMOL, "qGlc"), (QLAC_PMOL, "qLac"),
              (QGLN_D, "qGln"), (QGLU_D, "qGlu"), (Y_LG, "Y Lac/Glc")]
    tables = [pd.read_csv(io.StringIO(view["summary_csv"]), dtype={"Clone": str, "Rep": str},
                          float_precision="round_trip") for view in (exp_view, stat_view)]
    labels = [(metric, label) for metric, label in labels
              if any(metric in table and table[metric].notna().any() for table in tables)]
    metrics = [(metric, label, "") for metric, label in labels]
    comparisons = []
    for phase, table in zip(("exp", "stat"), tables):
        if config["stats_enabled"]:
            rows = _control_comparisons(table, metrics, _state["clones"], control, alpha,
                                        "heatmap", config["test_method"])
            comparisons.extend([{**row, "phase": phase} for row in rows])
    if comparisons and config["test_method"] == "welch_holm":
        for row, p in zip(comparisons, _holm_adjust([row["p_value"] for row in comparisons])):
            row.update(p_adjusted=p, significant=p is not None and p < alpha,
                       family="all displayed parameters, clones and phases", family_size=len(comparisons))
    lookup = {(row["phase"], row["parameter"], row["clone"]): row for row in comparisons}
    traces, shapes, annotations, values = [], [], [], []
    n = len(clones)
    for phase_index, (phase, title, view, table) in enumerate(zip(
            ("exp", "stat"), ("Exponential", "Stationary"), (exp_view, stat_view), tables)):
        xs = [phase_index * (n + .55) + index for index in range(n)]
        z, text, custom = [], [], []
        for row_index, (metric, label) in enumerate(labels):
            reference = table.loc[table.Clone == control, metric].dropna()
            mean = float(reference.mean()) if len(reference) else np.nan
            sd = float(reference.std(ddof=1)) if len(reference) >= 2 else np.nan
            usable = bool(len(reference) >= 2 and np.isfinite(mean) and mean != 0 and
                          np.isfinite(sd) and (sd == 0 or abs(mean) / sd > 2.48))
            row_z, row_text, row_custom = [], [], []
            for x, clone in zip(xs, clones):
                observations = table.loc[table.Clone == clone, metric].dropna()
                clone_mean = float(observations.mean()) if len(observations) else np.nan
                change = (clone_mean - mean) / abs(mean) * 100 if usable and np.isfinite(clone_mean) else np.nan
                test = lookup.get((phase, metric, clone), {})
                status = "ok" if np.isfinite(change) else "missing_clone_data" if usable else "unstable_reference"
                row_z.append(_v(change))
                row_text.append(f"{change:+.0f}" if np.isfinite(change) else "")
                row_custom.append([clone, control, phase, label, _v(clone_mean), _v(mean), _v(sd),
                                   test.get("p_adjusted"), status, view["config"]["growth_start"] if metric == MU else view["config"]["start"],
                                   view["config"]["growth_end"] if metric == MU else view["config"]["end"]])
                values.append({"phase": phase, "parameter": metric, "label": label, "clone": clone,
                               "control": control, "mean": _v(clone_mean), "n_cultures": len(observations),
                               "control_mean": _v(mean), "control_sd": _v(sd), "change_pct": _v(change),
                               "p_adjusted": test.get("p_adjusted"), "significant": bool(test.get("significant")),
                               "status": status})
                if not np.isfinite(change):
                    shapes.append({"type": "rect", "xref": "x", "yref": "y", "x0": x-.5, "x1": x+.5,
                                   "y0": row_index-.5, "y1": row_index+.5, "fillcolor": "white",
                                   "line": {"color": "#bbbbbb", "width": .8}, "layer": "below"})
                    for shift in np.arange(-.75, 1, .25):
                        lo, hi = max(-.5, -.5-shift), min(.5, .5-shift)
                        shapes.append({"type": "line", "xref": "x", "yref": "y", "x0": x+lo, "x1": x+hi,
                                       "y0": row_index+lo+shift, "y1": row_index+hi+shift,
                                       "line": {"color": "#bbbbbb", "width": 1}, "layer": "below"})
                elif test.get("significant"):
                    shapes.append({"type": "circle", "xref": "x", "yref": "y",
                                   "x0": x+.27, "x1": x+.40, "y0": row_index-.40, "y1": row_index-.27,
                                   "fillcolor": "black", "line": {"color": "white", "width": 1.4}})
            z.append(row_z); text.append(row_text); custom.append(row_custom)
        if n and labels:
            traces.append({"type": "heatmap", "x": xs, "y": list(range(len(labels))), "z": z, "text": text,
                           "customdata": custom, "texttemplate": "%{text}", "textfont": {"size": 15},
                           "zmin": -100, "zmax": 100, "zmid": 0, "xgap": 3, "ygap": 3,
                           "hoverongaps": True, "showscale": phase_index == 1,
                           "colorbar": {"title": {"text": f"Change vs {control} (%)", "side": "right"},
                                        "tickvals": [-100, -50, 0, 50, 100], "thickness": 17, "len": 1},
                           "hovertemplate": "<b>%{customdata[0]} · %{customdata[2]}</b><br>%{customdata[3]}: %{text}%<br>Mean: %{customdata[4]:.5g}<br>Control %{customdata[1]}: %{customdata[5]:.5g} ± %{customdata[6]:.3g}<br>p adjusted: %{customdata[7]}<br>%{customdata[8]}<br>Window: %{customdata[9]} to %{customdata[10]} h<extra></extra>"})
            annotations.append({"x": float(np.mean(xs)), "y": 1.075, "xref": "x", "yref": "paper",
                                "text": f"<b>{title}</b><br>{view['config']['start']:g} to {view['config']['end']:g} h",
                                "showarrow": False, "yanchor": "bottom", "font": {"size": 14}})
            for x, clone in zip(xs, clones):
                shapes.append({"type": "rect", "xref": "x", "yref": "paper", "x0": x-.28, "x1": x+.28,
                               "y0": 1.025, "y1": 1.055, "fillcolor": _state["pal"][clone],
                               "line": {"color": "black", "width": .8}})
    plots = {}
    if traces:
        xs = traces[0]["x"] + traces[1]["x"]
        layout = {"title": {"text": f"Parameters relative to {control}", "y": .98}, "height": 540,
                  "margin": {"t": 135, "r": 110, "b": 55, "l": 110},
                  "xaxis": {"tickmode": "array", "tickvals": xs, "ticktext": clones*2,
                            "range": [-.5, xs[-1]+.5], "constrain": "domain", "zeroline": False},
                  "yaxis": {"tickmode": "array", "tickvals": list(range(len(labels))),
                            "ticktext": [label for _, label in labels], "range": [len(labels)-.5, -.5],
                            "scaleanchor": "x", "scaleratio": 1, "zeroline": False},
                  "shapes": shapes, "annotations": annotations, "meta": {"window": config}}
        plots = {"Change_vs_control": _style_plot({"traces": traces, "layout": layout})}
    notes = ["Change (%) = 100 × (clone mean − control mean) / |control mean|, separately for each phase.",
             "Colors saturate at ±100%. Printed percentages retain the actual value.",
             "Hatched cells have missing data or an unstable reference: |control mean| / SD must exceed 2.48, with at least two cultures.",
             f"Growth estimates and their windows are recorded separately. Statistical method: {config['test']}."]
    if not clones:
        notes.append("Select a dataset with at least two clones to compare against a control.")
    view = {"config": config, "plots": plots, "notes": notes, "statistics": comparisons,
            "summary_csv": pd.concat([table.assign(phase=phase) for phase, table in zip(("exp", "stat"), tables)]).to_csv(index=False),
            "statistics_csv": pd.DataFrame(comparisons).to_csv(index=False),
            "heatmap_csv": pd.DataFrame(values).to_csv(index=False)}
    _state.setdefault("window_views", {})["heatmap"] = {"kind": "relative_heatmap"}
    return view


def make_window_view(start, end, phase="exp", stats_enabled=False, control=None, alpha=.05, kind="bars",
                     test_method="welch_holm", growth_method="duration_weighted", growth_start=None, growth_end=None):
    """Recalculate a bar/heatmap view from cached kinetics, without re-uploading."""
    if not _state:
        raise RuntimeError("Load and analyze a CSV first.")
    start, end, alpha = float(start), float(end), float(alpha)
    if phase not in {"exp", "stat"} or kind not in {"bars", "heatmap"}:
        raise ValueError("Unknown view or phase.")
    if not math.isfinite(alpha) or not 0 < alpha < 1:
        raise ValueError("Alpha must be between 0 and 1.")
    if stats_enabled and control not in _state["clones"]:
        raise ValueError("Select a control clone from the loaded file.")
    if test_method not in {"welch_holm", "anova_tukey"} or growth_method not in {"duration_weighted", "log_linear"}:
        raise ValueError("Unknown growth or comparison method.")
    growth_start = start if growth_start is None else float(growth_start)
    growth_end = end if growth_end is None else float(growth_end)
    if not (math.isfinite(growth_start) and math.isfinite(growth_end) and 0 <= growth_start < growth_end):
        raise ValueError("Growth window requires 0 ≤ start < end.")
    phase_method = _state["df"].attrs.get("phase_method", DEFAULT_PHASE_METHOD)
    config = {"start": start, "end": end, "phase": phase, "stats_enabled": bool(stats_enabled),
              "control": control, "alpha": alpha, "kind": kind, "test": "ANOVA + Tukey HSD" if test_method == "anova_tukey" else "Welch two-sided",
              "test_method": test_method, "growth_method": growth_method, "growth_start": growth_start, "growth_end": growth_end,
              "correction": "Tukey HSD" if test_method == "anova_tukey" else "Holm", "family": "all displayed parameters and clones" if kind == "heatmap" else "clones within each parameter",
              **_estimator_labels(phase_method),
              "yield_limits": _state["df"].attrs.get("yield_limits", {})}
    summary = _summarise_window(_state["df"], start, end, _state.get("fluor_set"))
    if growth_method == "log_linear":
        summary = _growth_summary(summary, growth_start, growth_end)
    metrics = [m for m in _window_metrics(_state["df"], _state.get("fluor_set"))
               if m[0] in summary and summary[m[0]].notna().any()]
    comparisons = (_control_comparisons(summary, metrics, _state["clones"], control, alpha, kind, test_method)
                   if stats_enabled else [])
    log_linear = growth_method == "log_linear"
    complete = ("Bars show mean ± SD across cultures. Complete intervals only; window edges are not "
                "interpolated and missing values are not filled in.")
    if phase_method == PHASE_DURATION:
        scope = "every parameter except μ" if log_linear else "every parameter"
        notes = [f"One value per independent culture: {scope} is the mean of its interval values, "
                 f"weighted by interval duration. This method does not close the mass balance. {complete}",
                 "Interval yields require net consumption above the configured threshold in that interval. "
                 "The CSV keeps the number of intervals and hours covered for each parameter."]
    else:
        weighted = ("The cytometry derivatives are" if log_linear else "μ and the cytometry derivatives are")
        notes = ["One value per independent culture: q = total balance / cell integral over those same intervals; "
                 f"yields = ratio of totals with both components measured. {weighted} weighted by hours. {complete}",
                 "Yields require positive net consumption above the configured threshold, accumulated by "
                 "number of intervals and mean window volume. The CSV keeps the totals, thresholds and "
                 "available coverage even when the yield cannot be calculated."]
    if log_linear:
        notes.append(f"μ: regression of ln(VCD) on pre-feed samples between {growth_start:g} and {growth_end:g} h. R² requires at least three points.")
    if not metrics:
        notes.append("No parameter can be calculated from complete intervals in this window.")
    partial = sum(int(((summary[f"{metric}_coverage_h"] < end - start) & summary[metric].notna()).sum())
                  for metric, _, _ in metrics)
    if partial:
        notes.append(f"{partial} culture/parameter estimates cover only part of the window. "
                     "Check the hours covered per culture in the CSV before interpreting the comparisons.")
    if stats_enabled:
        notes.append(f"{config['test']} vs {control}; {config['correction']} over " +
                     ("all heatmap comparisons." if kind == "heatmap" else "the clones of each parameter.") +
                     " * p<0.05; ** p<0.01; *** p<0.001 (adjusted p).")
        unavailable = sum(r["p_value"] is None for r in comparisons)
        if unavailable:
            notes.append(f"{unavailable} comparisons could not be calculated: they need ≥2 cultures per group and estimable "
                         "variation; see the table. A missing symbol does not demonstrate equality.")
    heatmap_rows = []
    if kind == "heatmap":
        plots, heatmap_rows = _window_heatmap(summary, metrics, comparisons, config)
        notes.append("Z = (clone mean - mean across clones) / SD across clone means (ddof=0), per parameter. "
                     "Constant rows: Z=0; with fewer than two measured clones Z cannot be calculated. "
                     "The tests use the original per-culture values, not the Z values.")
    else:
        plots = _window_bars(summary, metrics, comparisons, config)
    stat_columns = ["parameter", "label", "clone", "control", "n_clone", "n_control", "difference",
                    "t_statistic", "p_value", "p_adjusted", "significant", "status", "correction", "family", "family_size", "p_anova"]
    view = {"config": config, "plots": plots, "notes": notes, "statistics": comparisons,
            "summary_csv": summary.to_csv(index=False),
            "statistics_csv": pd.DataFrame(comparisons, columns=stat_columns).to_csv(index=False),
            "heatmap_csv": pd.DataFrame(heatmap_rows).to_csv(index=False) if heatmap_rows else ""}
    slot = "heatmap" if kind == "heatmap" else phase
    _state.setdefault("window_views", {})[slot] = {key: config[key] for key in
        ["start", "end", "phase", "stats_enabled", "control", "alpha", "kind",
         "test_method", "growth_method", "growth_start", "growth_end"]}
    return view


def make_window_view_json(config_json):
    return make_window_view(**json.loads(str(config_json)))


def update_comparison_views_json(request_json):
    """Apply one shared control/statistics setting to all views atomically.

    Reserve gray for the control and place it first. Preserve the underlying
    palette so changing the control restores the previous clone colors.
    """
    if not _state:
        raise RuntimeError("Load and analyze a CSV first.")
    request = json.loads(str(request_json))
    settings, windows = request["settings"], request["windows"]
    base_clones = list(_state.get("base_clones", _state["df"]["Clone"].unique().tolist()))
    control = settings.get("control")
    if control not in base_clones:
        raise ValueError("Select a control clone from the loaded file.")
    alpha = float(settings.get("alpha", .05))
    if not math.isfinite(alpha) or not 0 < alpha < 1:
        raise ValueError("Alpha must be between 0 and 1.")
    settings = {"control": control, "stats_enabled": bool(settings.get("stats_enabled", False)), "alpha": alpha,
                "test_method": settings.get("test_method", "welch_holm"),
                "ivcd_basis": settings.get("ivcd_basis", _state.get("ivcd_basis", "biological"))}
    if settings["ivcd_basis"] not in {"biological", "measured"}:
        raise ValueError("Unknown cell integral basis.")
    parsed = {}
    for phase in ["exp", "stat"]:
        start, end = float(windows[phase]["start"]), float(windows[phase]["end"])
        if not (math.isfinite(start) and math.isfinite(end) and 0 <= start < end):
            raise ValueError(f"The {phase} window requires 0 ≤ start < end, in hours.")
        parsed[phase] = {"start": start, "end": end, "phase": phase,
                         "growth_method": windows[phase].get("growth_method", "duration_weighted"),
                         "growth_start": windows[phase].get("growth_start"), "growth_end": windows[phase].get("growth_end")}
    heatmap_phase = windows["heatmap"].get("phase", "exp")
    relative = windows["heatmap"].get("mode") == "relative"
    if not relative and heatmap_phase not in parsed:
        raise ValueError("Unknown heatmap phase.")
    ordered = [control] + [clone for clone in base_clones if clone != control]
    # A superseded request may have updated Python while the browser discarded
    # its response. Compare against the order actually displayed by the client.
    order_changed = ordered != request.get("clone_order", _state["clones"])
    previous = _state.copy()
    try:
        _state["window_views"] = dict(_state.get("window_views", {}))
        _state["base_clones"] = base_clones
        _state["clones"] = ordered
        control_changed = control != previous.get("comparison_settings", {}).get("control")
        _state["control_color"] = CONTROL_COLOR if control_changed else _state.get("control_color", CONTROL_COLOR)
        _state["comparison_settings"] = settings
        ivcd_changed = settings["ivcd_basis"] != _state.get("ivcd_basis", "biological")
        _state["ivcd_basis"] = settings["ivcd_basis"]
        base_pal = dict(_state.get("base_pal", _state["pal"]))
        _state["base_pal"] = base_pal
        pal = _control_palette(base_pal, control, _state["control_color"])
        palette_changed = pal != _state["pal"]
        _state["pal"] = pal
        view_settings = {key: value for key, value in settings.items() if key != "ivcd_basis"}
        views = {phase: make_window_view(**window, **view_settings) for phase, window in parsed.items()}
        views["heatmap"] = (make_relative_heatmap(views["exp"], views["stat"]) if relative else
                            make_window_view(**parsed[heatmap_phase], **view_settings, kind="heatmap"))
        plots = {"bars": views["exp"]["plots"], "stationary": views["stat"]["plots"],
                 "heatmap": views["heatmap"]["plots"]}
        if order_changed or palette_changed or ivcd_changed:
            df, pal, fluor = _state["df"], _state["pal"], _state.get("fluor_set")
            show_postfeed = _state.get("show_postfeed", True)
            plots.update(scatter=_scatter_data(df, ordered, pal, fluor, show_postfeed),
                         lines=_lines_data(df, ordered, pal, fluor, show_postfeed),
                         correlations=_correlations_data(df, ordered, pal))
        return {"settings": settings, "clones": ordered, "window_views": views, "plots": plots,
                "palette": pal, "base_palette": base_pal}
    except Exception:
        _state.clear()
        _state.update(previous)
        raise


# ── Public entry points ────────────────────────────────────────────────────────

def regenerate_plots(palette_json):
    """
    Re-build all plot specs with a user-supplied colour palette.
    Called from JavaScript after the user changes clone colours.

    palette_json : str  – JSON object mapping clone names to hex colours,
                          e.g. '{"Control": "#000000", "Clone1": "#FF0066"}'

    Returns the same {scatter, lines, bars, correlations} structure as
    run_analysis() so the caller can simply swap results.plots.
    """
    if not _state:
        raise RuntimeError("No analysis loaded. Run run_analysis() first.")
    custom    = json.loads(str(palette_json))
    df_kin       = _state["df"]
    clones       = _state["clones"]
    summary      = _state["summary"]
    fluor_set    = _state.get("fluor_set")
    show_postfeed = _state.get("show_postfeed", True)
    # User colours take priority; fall back to defaults for unlisted clones
    default   = _palette(clones)
    base_pal  = {c: custom.get(str(c), default[c]) for c in clones}
    _state["base_pal"] = base_pal
    control = _state.get("comparison_settings", {}).get("control")
    _state["control_color"] = custom.get(control, _state.get("control_color", CONTROL_COLOR))
    pal = _control_palette(base_pal, control, _state["control_color"])
    _state["pal"] = pal   # keep custom correlations in sync
    cached = dict(_state.get("window_views", {}))
    views = {slot: make_window_view(**config) for slot, config in cached.items()
             if slot != "heatmap" or config.get("kind") != "relative_heatmap"}
    if cached.get("heatmap", {}).get("kind") == "relative_heatmap":
        views["heatmap"] = make_relative_heatmap(views["exp"], views["stat"])
    return {
        "scatter":      _scatter_data(df_kin, clones, pal, fluor_set, show_postfeed),
        "lines":        _lines_data(df_kin, clones, pal, fluor_set, show_postfeed),
        "bars":         views["exp"]["plots"] if "exp" in views else _bars_data(summary, clones, pal, fluor_set),
        "stationary":   views["stat"]["plots"] if "stat" in views else {},
        "heatmap":      views["heatmap"]["plots"] if "heatmap" in views else {},
        "correlations": _correlations_data(df_kin, clones, pal),
    }


def run_analysis(csv_text, exp_phase_start=0.0, exp_phase_end=96.0,
                 skip_first_row=None, progress_cb=None, use_volume=True,
                 fluor_channels=None, volume_after_sampling=True, feed_start_hr=None,
                 min_delta_glucose=DEFAULT_MIN_GLC, min_delta_glutamine=DEFAULT_MIN_GLN,
                 phase_method=DEFAULT_PHASE_METHOD):
    """
    Main function called from JavaScript via Pyodide.

    Parameters
    ----------
    use_volume : bool
        When True (default), request hybrid fed-batch. Vol_mL and post-feed
        markers are required; missing prerequisites fall back to batch with
        explicit warnings. When False, force concentration-based batch even
        when Vol_mL is present. The browser starts in batch mode.
    fluor_channels : str or None
        Comma-separated list of fluorescence channel labels to include,
        e.g. "GFP,TMRM". None (default) means all channels with data are
        included (legacy Python API). An empty string excludes cytometry columns
        before validation and calculation. The browser defaults to cytometry off.
    feed_start_hr : float or None
        Optional manual feeding onset, used only in fed-batch mode; None detects
        the first post-feed measurement separately per culture. Volumes and feed
        markers are still required. Intervals crossing an unmeasured onset are
        excluded. This parameter does not set a growth-phase summary window.
    phase_method : {'integral', 'duration_weighted'}
        How a phase rate is condensed from its intervals.

        'integral' (default) gives each rate its own measured balance over the
        matching cell exposure, and each yield a ratio of paired totals. It is
        the only one that closes the balance: rate × phase cell exposure
        returns the substrate actually consumed.

        'duration_weighted' is how Clonalyzer worked up to December 2026: the
        mean of the interval values weighted by interval duration, the same way
        for every parameter. It is kept so that earlier results can be
        reproduced and compared, not because it is equivalent.

        On the SFH fed-batch dataset the balance closes to 0.000000 % under
        'integral' and misses by up to 7.56 % under 'duration_weighted'.
        The choice moves phase rates by up to 16 %.

        Both methods duration-weight μ and the fluorescence derivatives, which
        are not balances over a consumed quantity.

    min_delta_glucose, min_delta_glutamine : float
        Nonnegative yield-denominator screening limits, in g/L and mmol/L.
        Defaults 0.1 and 0.05 follow SFH; they are not instrument specifications.
        Rates themselves are not filtered by these limits.

    Returns a dict with keys:
        info           – dataset metadata (includes 'scenario', 'active_fluor')
        processed_csv  – full kinetics CSV as string
        summary_csv    – exp-phase summary CSV as string
        avail_cols     – list of [label, colname] for custom correlation selectors
        plots          – {scatter, lines, bars, correlations}
                         each value is {fname: {traces, layout}} for Plotly.js
    """
    def cb(msg, pct):
        if progress_cb is not None:
            progress_cb(msg, pct)

    # Parse user-selected fluorescence channels.
    # None → no filter, include all channels that have data in the CSV.
    # ""  → user explicitly deselected all channels; show none.
    if fluor_channels is None:
        fluor_set = None
    else:
        fluor_set = {lbl.strip() for lbl in str(fluor_channels).split(",") if lbl.strip()}

    cb("Loading and cleaning data…", 5)
    _state.clear()
    exp_phase_start, exp_phase_end = float(exp_phase_start), float(exp_phase_end)
    if not (math.isfinite(exp_phase_start) and math.isfinite(exp_phase_end)
            and 0 <= exp_phase_start < exp_phase_end):
        raise ValueError("The exponential window requires 0 ≤ start < end, in hours.")
    if not use_volume:
        feed_start_hr = None
    elif feed_start_hr is not None:
        feed_start_hr = float(feed_start_hr)
        if not math.isfinite(feed_start_hr) or feed_start_hr < 0:
            raise ValueError("Feeding onset must be a finite hour ≥ 0.")
    df = _load(csv_text, skip_first_row, fluor_set=fluor_set)
    warnings = list(df.attrs.get("warnings", []))
    has_feed = bool(df[FEED_COL].any())

    requested_mode = "fedbatch" if bool(use_volume) else "batch"
    mode_warnings = []
    has_vol_col = bool(df.attrs.get("has_vol_col", VOL_COL in df.columns))
    has_feed_col = bool(df.attrs.get("has_feed_col", FEED_COL in df.columns))
    has_true_postfeed = bool(df.attrs.get("has_true_postfeed", False))
    use_fedbatch_effective = bool(use_volume) and has_vol_col and has_feed_col and has_true_postfeed
    if feed_start_hr is not None and not use_fedbatch_effective:
        raise ValueError("A manual feeding onset requires Vol_mL and post-feed samples marked with "
                         "is_post_feed. The hour alone does not replace the pre/post measurements "
                         "needed to separate feed from metabolism.")

    if bool(use_volume):
        missing_reqs = []
        if not has_vol_col:
            missing_reqs.append(VOL_COL)
        if not has_feed_col:
            missing_reqs.append(FEED_COL)
        if missing_reqs:
            joined = ", ".join(missing_reqs)
            mode_warnings.append(
                f"Fed-batch was requested, but the CSV is missing required column(s): {joined}. "
                "Results were generated using batch-style concentration-based calculations."
            )
        elif not has_true_postfeed:
            mode_warnings.append(
                "Fed-batch was requested, but no rows were marked with is_post_feed = TRUE. "
                "Results were generated using batch-style concentration-based calculations."
            )

    if use_volume and has_feed and VOL_COL in df and df[VOL_COL].isna().any():
        raise ValueError("Fed-batch requires Vol_mL in every row to compute mass balances.")
    if use_fedbatch_effective and VOL_COL in df and REMOVED_COL in df:
        if df[REMOVED_COL].isna().any():
            raise ValueError("Vol_Removed_mL: fill in the withdrawn volumes (use 0 when no sample was taken).")
        if not volume_after_sampling and (df[REMOVED_COL] >= df[VOL_COL]).any():
            raise ValueError("The withdrawn volume must be smaller than Vol_mL.")
        warnings.append("Sampling withdrawal is corrected; Vol_mL is read as recorded "
                        + ("after" if volume_after_sampling else "before") + " sampling.")
    elif use_fedbatch_effective and has_feed:
        warnings.append("No Vol_Removed_mL: the balances do not correct for sampling losses.")
    if has_feed and df["Glu_mM"].isna().any():
        warnings.append("Glu_mM incomplete: qGlu and Y Glu/Gln are computed only when both endpoints are measured; "
                        "post-feed glutamate is not inferred without the feed composition.")

    cb("Computing kinetics…", 20)
    df_kin  = _compute(df, float(exp_phase_start), float(exp_phase_end),
                       use_volume=use_fedbatch_effective, fluor_set=fluor_set,
                       volume_after_sampling=bool(volume_after_sampling), feed_start_hr=feed_start_hr,
                       min_delta_glucose=min_delta_glucose, min_delta_glutamine=min_delta_glutamine,
                       phase_method=phase_method)
    if use_fedbatch_effective:
        warnings.append(f"Manual feeding onset: {feed_start_hr:g} h (all cultures)."
                        if feed_start_hr is not None else
                        "Feeding onset detected per culture from the first is_post_feed = TRUE sample.")
    excluded_boundaries = int((df_kin["calculation_basis"] == "feed_boundary_excluded").sum())
    if excluded_boundaries:
        warnings.append(f"{excluded_boundaries} intervals excluded because they contain the manual feeding onset "
                        "without a post-feed sample at that boundary. Their rates and cumulative integrals stay "
                        "unknown; rates are computed for the measured intervals that follow.")
    df_kin  = _add_carbon_metrics(df_kin)
    df_kin = _add_measured_ivcd(df_kin)
    summary = _summarise(df_kin, fluor_set=fluor_set)
    if not df_kin["in_exp_window"].any():
        warnings.append("The exponential window contains no complete intervals; adjust start and end.")
    if phase_method == PHASE_DURATION:
        warnings.append("Duration-weighted phase summaries: each parameter is the mean of its interval values, "
                        "weighted by interval duration. This method does not close the mass balance.")
    else:
        warnings.append("Integral phase summaries: q = sum of balances / matching cell integral; "
                        "yields = ratio of paired totals. μ and the cytometry derivatives keep their time "
                        "weighting. The CSV includes totals, integrals, thresholds and coverage.")
    limits = df_kin.attrs["yield_limits"]
    warnings.append(f"Yield consumption thresholds: glucose > {limits['min_delta_glucose_g_L']:g} g/L "
                    f"and glutamine > {limits['min_delta_glutamine_mM']:g} mM per {'interval' if phase_method == PHASE_DURATION else 'equivalent interval'}. "
                    "These are configurable filters, not analyzer resolution specifications. They do not filter q.")

    base_clones = df_kin["Clone"].unique().tolist()
    control = base_clones[0]
    clones = [control] + [c for c in base_clones if c != control]
    base_pal = _palette(base_clones)
    pal = _control_palette(base_pal, control)
    comparison_settings = {"control": control, "stats_enabled": False, "alpha": .05}

    show_postfeed = use_fedbatch_effective

    _state.clear()
    _state.update({"df": df_kin, "clones": clones, "base_clones": base_clones, "pal": pal,
                   "base_pal": base_pal, "comparison_settings": comparison_settings, "control_color": CONTROL_COLOR,
                   "summary": summary, "fluor_set": fluor_set, "ivcd_basis": "biological",
                   "show_postfeed": show_postfeed})

    avail_cols = [
        [label, col] for label, col in CUSTOM_CORR_COLS
        if col in df_kin.columns and not df_kin[col].isna().all()
    ]

    cb("Building scatter charts…", 35)
    scatter = _scatter_data(df_kin, clones, pal, fluor_set, show_postfeed)

    cb("Building line charts…", 52)
    lines   = _lines_data(df_kin, clones, pal, fluor_set, show_postfeed)

    cb("Building bar charts…", 68)
    exp_view = make_window_view(exp_phase_start, exp_phase_end, control=control)
    stat_start = exp_phase_end
    stat_end = max(float(df["t_hr"].max()), stat_start + 24)
    stat_view = make_window_view(stat_start, stat_end, phase="stat", control=control)
    heatmap_view = make_relative_heatmap(exp_view, stat_view)
    bars = exp_view["plots"]

    cb("Building correlation charts…", 84)
    corr    = _correlations_data(df_kin, clones, pal)

    cb("Done!", 100)

    has_any_postfeed = bool((df_kin[FEED_COL] == True).any())
    if use_fedbatch_effective and VOL_COL in df_kin.columns:
        scenario = SCENARIO_VAR if has_any_postfeed else SCENARIO_CONST
    else:
        scenario = SCENARIO_CONST

    batch_postfeed_warning = (not bool(use_volume)) and has_any_postfeed
    n_postfeed_rows = int((df_kin[FEED_COL] == True).sum()) if batch_postfeed_warning else 0

    # Channels that are both enabled by the user AND have data in the CSV
    active_fluor = [lbl for _, _, lbl in _active_fluor(df_kin, fluor_set)]
    # Channels that are enabled by the user (regardless of whether data is present)
    all_labels   = [lbl for _, _, lbl in FLUOR_CHANNELS]
    enabled_fluor = [lbl for lbl in all_labels
                     if fluor_set is None or lbl in fluor_set]
    if fluor_set and not active_fluor:
        warnings.append("Cytometry was enabled, but there are no measurements in the selected channels.")

    return {
        "info": {
            "n_clones":      int(df_kin["Clone"].nunique()),
            "n_reps":        int(df_kin["Rep"].nunique()),
            "n_timepoints":  int(df_kin["t_hr"].nunique()),
            "n_rows":        int(len(df_kin)),
            "clones":        clones,
            "palette":       {str(c): pal[c] for c in clones},
            "default_palette": {str(c): color for c, color in _palette(clones).items()},
            "base_palette": dict(base_pal),
            "comparison_settings": comparison_settings,
            "active_fluor":  active_fluor,   # channels with data
            "enabled_fluor": enabled_fluor,  # channels enabled in UI
            "cytometry_requested": bool(enabled_fluor),
            "feed_start_source": "manual" if feed_start_hr is not None else "csv" if use_fedbatch_effective else "not_applicable",
            "feed_start_hr": feed_start_hr,
            **_estimator_labels(phase_method),
            "yield_limits": limits,
            "requested_mode": requested_mode,
            "effective_mode": "fedbatch" if use_fedbatch_effective else "batch",
            "mode_warnings": mode_warnings,
            "scenario":      scenario,
            "batch_postfeed_warning": batch_postfeed_warning,
            "n_postfeed_rows": n_postfeed_rows,
            "warnings": warnings,
            "input_format": df.attrs.get("input_format", {}),
            "time_range_h": [float(df["t_hr"].min()), float(df["t_hr"].max())],
        },
        "avail_cols":    avail_cols,
        "processed_csv": df_kin.to_csv(index=False),
        "summary_csv":   summary.to_csv(index=False),
        "window_views": {"exp": exp_view, "stat": stat_view, "heatmap": heatmap_view},
        "plots": {
            "scatter":      scatter,
            "lines":        lines,
            "bars":         bars,
            "stationary":   stat_view["plots"],
            "heatmap":      heatmap_view["plots"],
            "correlations": corr,
        },
    }
