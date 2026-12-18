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

PALETTE = ["#000000","#FF0066","#107F80","#F0E442",
           "#0072B2","#D55E00","#CC79A7","#999999"]

# Columns that must be present in every dataset
REQUIRED_COLS = ["t_hr", "Clone", "Rep", "VCD"]
MEASUREMENT_COLS = ["DCD", "Viab_pct", "rP_mg_L", "Glc_g_L",
                    "Lac_g_L", "Gln_mM", "Glu_mM"]
REMOVED_COL = "Vol_Removed_mL"
INTERVAL_START = "interval_start_hr"
INTERVAL_DT = "interval_duration_h"

# Vol_mL is OPTIONAL — its presence/absence determines the calculation scenario:
#   present  → variable-volume: mass balances with ITVC normalization
#   absent   → constant-volume: concentration-based with IVCD normalization
VOL_COL = "Vol_mL"

# is_post_feed is optional; defaults to False when absent (batch/constant-volume datasets)
FEED_COL = "is_post_feed"

OPTIONAL_COLS = [
    "GFP_mean","GFP_std","TMRM_mean","TMRM_std",
    "Bodipy_mean","Bodipy_std","CellROX_mean","CellROX_std",
]

PROCESS_COLS = ["OsM", "pH", "O2", "CO2"]

SCENARIO_VAR   = "variable_volume"   # Vol_mL present
SCENARIO_CONST = "constant_volume"   # Vol_mL absent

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
    return {c: PALETTE[i % len(PALETTE)] for i, c in enumerate(clones)}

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

def _load(csv_text: str, skip_first_row=None) -> pd.DataFrame:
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
        raise ValueError("No se encontró el encabezado. Se requieren t_hr, Clone, Rep y VCD "
                         "en la primera o segunda fila (separador: coma, punto y coma o tabulación).")
    if len(names) != len(set(names)):
        raise ValueError("Hay nombres de columna duplicados en el encabezado.")
    try:
        df = pd.read_csv(io.StringIO(csv_text), sep=delimiter, header=header_row,
                         dtype=str, keep_default_na=False)
    except pd.errors.ParserError as exc:
        raise ValueError("El CSV tiene filas con distinto número de campos. "
                         "Con decimales de coma, usa punto y coma como separador.") from exc
    df.columns = names
    original_cols = set(names)
    df = df.apply(lambda s: s.str.strip()).replace("", np.nan).dropna(how="all")
    if df.empty:
        raise ValueError("El CSV no contiene mediciones.")
    warnings = []
    for col in ["Clone", "Rep"]:
        if df[col].isna().any():
            raise ValueError(f"{col}: hay identificadores vacíos.")
        df[col] = df[col].astype(str)
    if FEED_COL not in df:
        df[FEED_COL] = False
    else:
        tokens = df[FEED_COL].fillna("false").str.lower()
        true_values = {"true", "1", "si", "sí", "yes"}
        false_values = {"false", "0", "no"}
        invalid = ~tokens.isin(true_values | false_values)
        if invalid.any():
            raise ValueError("is_post_feed: usa TRUE/FALSE, 1/0 o sí/no.")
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
            raise ValueError(f"{col}: valores no numéricos o infinitos en filas {rows}.")
        df[col] = values
    for col in ["t_hr", "VCD"]:
        if df[col].isna().any():
            raise ValueError(f"{col}: no puede haber valores vacíos.")
    nonnegative = ["t_hr", "VCD", "DCD", "rP_mg_L", "Glc_g_L", "Lac_g_L",
                   "Gln_mM", "Glu_mM", REMOVED_COL]
    for col in nonnegative:
        if col in df and (df[col] < 0).any():
            raise ValueError(f"{col}: hay valores negativos.")
    if VOL_COL in df and (df[VOL_COL].dropna() <= 0).any():
        raise ValueError("Vol_mL: el volumen debe ser mayor que cero.")
    if ((df["Viab_pct"] < 0) | (df["Viab_pct"] > 100)).any():
        raise ValueError("Viab_pct: la viabilidad debe estar entre 0 y 100.")
    if df.duplicated(["Clone", "Rep", "t_hr", FEED_COL]).any():
        raise ValueError("Hay muestras duplicadas para Clone × Rep × t_hr × is_post_feed. "
                         "Usa identificadores de réplica distintos; se permite una pareja pre/post por tiempo.")
    for col in MEASUREMENT_COLS + [c for c in OPTIONAL_COLS if c in df]:
        count = int(df[col].isna().sum())
        if count:
            warnings.append(f"{col}: {count}/{len(df)} valores sin medir; no se rellenan ni se convierten en cero.")
    keys = ["Clone", "Rep", "t_hr"]
    pre_keys = pd.MultiIndex.from_frame(df.loc[~df[FEED_COL], keys])
    post_keys = pd.MultiIndex.from_frame(df.loc[df[FEED_COL], keys])
    unpaired = int((~post_keys.isin(pre_keys)).sum())
    if unpaired:
        warnings.append(f"{unpaired} muestras post-feed sin pareja pre-feed al mismo tiempo: "
                        "el intervalo que termina en ellas se excluye por contener una alimentación.")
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
             volume_after_sampling: bool = True) -> pd.DataFrame:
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

    # ── Scenario detection ────────────────────────────────────────────────────
    # has_vol_global: fed-batch mode requested AND Vol_mL is present.
    # Per-interval use_mass_balance flag is set inside the group loop.
    has_vol_global = (VOL_COL in df.columns) and bool(use_volume)
    active_fluor = _active_fluor(df, fluor_set)

    out_cols = [INTERVAL_START, INTERVAL_DT, MU, QGLC, QLAC, QGLC_PMOL, QLAC_PMOL, QP,
                QGLN_H, QGLN_D, QGLU_H, QGLU_D,
                Y_LG, Y_GQ, Y_XG, Y_XE, IVCD_INT, IVCD_CUM]
    if has_vol_global:
        out_cols += [ITVC_INT, ITVC_CUM]
    out_cols += [rc for _, rc, _ in active_fluor]
    for col in out_cols:
        df[col] = np.nan
    df["calculation_basis"] = "no_interval"

    for (_, _rep), grp in df.groupby(["Clone","Rep"], sort=False):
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

            # ── Yields (both scenarios) ───────────────────────────────────────
            if glc_consumed > 0:
                df.at[ic, Y_LG] = lac_produced / glc_consumed
            if gln_consumed > 0:
                df.at[ic, Y_GQ] = glu_produced / gln_consumed
            if glc_consumed_mmol > 0:
                df.at[ic, Y_XG] = delta_cells / glc_consumed_mmol
            if glu_produced_mmol > 0:
                df.at[ic, Y_XE] = delta_cells / glu_produced_mmol

    df[PHASE] = np.where(
        (df["t_hr"] >= exp_start) & (df["t_hr"] <= exp_end),
        PHASE_EXP, PHASE_STAT
    )
    df["in_exp_window"] = (df[INTERVAL_START] >= exp_start) & (df["t_hr"] <= exp_end)
    df.attrs["exp_window_h"] = exp_end - exp_start
    return df


def _summarise(df: pd.DataFrame, fluor_set=None) -> pd.DataFrame:
    exp = df[(df[PHASE] == PHASE_EXP) & df["in_exp_window"]]
    rate_map = [(QGLC_PMOL,"qGlc_pmol_exp"),(QLAC_PMOL,"qLac_pmol_exp"),(QP,"qP_exp"),
                (QGLN_D,"qGln_exp"),(QGLU_D,"qGlu_exp"),(QC_SPEC,"qC_exp"),
                (Y_LG,"Y_Lac_Glc_exp"),(Y_GQ,"Y_Glu_Gln_exp"),
                (Y_XG,"Y_cells_Glc_exp"),(Y_XE,"Y_cells_Glu_exp")]
    rate_map += [(rc, f"d{lbl}_dt_exp") for _, rc, lbl in _active_fluor(df, fluor_set)]

    records = []
    exp_groups = dict(tuple(exp.groupby(["Clone", "Rep"], sort=False)))
    for (clone, rep), _ in df.groupby(["Clone","Rep"], sort=False):
        grp = exp_groups.get((clone, rep), exp.iloc[:0])
        row = {"Clone": clone, "Rep": rep, "exp_window_h": df.attrs["exp_window_h"]}
        for col, key in [(MU, "mu_exp")] + rate_map:
            if col in grp.columns:
                valid = grp[col].notna() & (grp[INTERVAL_DT] > 0)
                row[key] = (np.average(grp.loc[valid, col], weights=grp.loc[valid, INTERVAL_DT])
                            if valid.any() else np.nan)
                row[f"{key}_n_intervals"] = int(valid.sum())
                row[f"{key}_coverage_h"] = float(grp.loc[valid, INTERVAL_DT].sum())
        records.append(row)
    return pd.DataFrame(records)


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
    df[C_CUM] = np.nan
    df[C_TOTAL] = np.nan
    if not sources:
        return df
    components = []
    for _, rate, carbon, _ in sources:
        q = df[rate]
        components.append(carbon * ((-q).clip(lower=0) if rate == QLAC_PMOL else q))
    df[QC_SPEC] = pd.concat(components, axis=1).sum(axis=1, min_count=len(components))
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
                        "marker": {"color": pal[c], "size": 8, "opacity": 0.8},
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
                                "opacity": 0.8,
                            },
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
                group[fname] = {"traces": traces, "layout": _ts_layout(ylabel, ylim)}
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
                            "opacity": 0.8,
                        },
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
            group[fname] = {"traces": traces, "layout": _ts_layout(ylabel, ylim, "x unified")}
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
                "marker":      {"color": pal[c], "opacity": 0.85},
                "showlegend":  True,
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
        group[fname] = {"traces": traces, "layout": layout}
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
                    "opacity": 0.8,
                },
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
    return {"traces": traces, "layout": layout}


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
            raise ValueError("Los límites de los ejes deben ser números finitos.")
        if lo is not None and hi is not None and lo >= hi:
            raise ValueError("El mínimo del eje debe ser menor que el máximo.")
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

    return {"traces": traces, "layout": layout}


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
    pal       = {c: custom.get(str(c), default[c]) for c in clones}
    _state["pal"] = pal   # keep custom correlations in sync
    return {
        "scatter":      _scatter_data(df_kin, clones, pal, fluor_set, show_postfeed),
        "lines":        _lines_data(df_kin, clones, pal, fluor_set, show_postfeed),
        "bars":         _bars_data(summary, clones, pal, fluor_set),
        "correlations": _correlations_data(df_kin, clones, pal),
    }


def run_analysis(csv_text, exp_phase_start=0.0, exp_phase_end=96.0,
                 skip_first_row=None, progress_cb=None, use_volume=True,
                 fluor_channels=None, volume_after_sampling=True):
    """
    Main function called from JavaScript via Pyodide.

    Parameters
    ----------
    use_volume : bool
        When True (default) and Vol_mL is present in the CSV, use the
        variable-volume (mass-balance) scenario. When False, force the
        constant-volume (concentration-based) scenario regardless of
        whether Vol_mL is in the CSV.
    fluor_channels : str or None
        Comma-separated list of fluorescence channel labels to include,
        e.g. "GFP,TMRM". None (default) means all channels with data are
        included. An empty string means no fluorescence channels are shown.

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
        raise ValueError("La ventana exponencial requiere 0 ≤ inicio < fin, en horas.")
    df = _load(csv_text, skip_first_row)
    warnings = list(df.attrs.get("warnings", []))
    has_feed = bool(df[FEED_COL].any())

    requested_mode = "fedbatch" if bool(use_volume) else "batch"
    mode_warnings = []
    has_vol_col = bool(df.attrs.get("has_vol_col", VOL_COL in df.columns))
    has_feed_col = bool(df.attrs.get("has_feed_col", FEED_COL in df.columns))
    has_true_postfeed = bool(df.attrs.get("has_true_postfeed", False))
    use_fedbatch_effective = bool(use_volume) and has_vol_col and has_feed_col and has_true_postfeed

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
        raise ValueError("Fed-batch requiere Vol_mL en todas las filas para calcular balances de masa.")
    if use_fedbatch_effective and VOL_COL in df and REMOVED_COL in df:
        if df[REMOVED_COL].isna().any():
            raise ValueError("Vol_Removed_mL: completa los volúmenes retirados (usa 0 si no hubo muestreo).")
        if not volume_after_sampling and (df[REMOVED_COL] >= df[VOL_COL]).any():
            raise ValueError("El volumen retirado debe ser menor que Vol_mL.")
        warnings.append("Se corrige el retiro de muestras; Vol_mL se interpreta "
                        + ("después" if volume_after_sampling else "antes") + " del muestreo.")
    elif use_fedbatch_effective and has_feed:
        warnings.append("Sin Vol_Removed_mL: los balances no corrigen pérdidas por muestreo.")
    if has_feed and df["Glu_mM"].isna().any():
        warnings.append("Glu_mM incompleto: qGlu y Y Glu/Gln solo se calculan con ambos extremos medidos; "
                        "no se infiere glutamato post-feed sin la composición del alimento.")

    cb("Computing kinetics…", 20)
    df_kin  = _compute(df, float(exp_phase_start), float(exp_phase_end),
                       use_volume=use_fedbatch_effective, fluor_set=fluor_set,
                       volume_after_sampling=bool(volume_after_sampling))
    df_kin  = _add_carbon_metrics(df_kin)
    summary = _summarise(df_kin, fluor_set=fluor_set)
    if not df_kin["in_exp_window"].any():
        warnings.append("La ventana exponencial no contiene intervalos completos; ajusta inicio y fin.")
    warnings.append("Resúmenes: media ponderada por duración de intervalos completos dentro de la ventana. "
                    "Se exportan número de intervalos y horas cubiertas por parámetro.")

    clones = df_kin["Clone"].unique().tolist()
    pal    = _palette(clones)

    show_postfeed = use_fedbatch_effective

    _state.clear()
    _state.update({"df": df_kin, "clones": clones, "pal": pal,
                   "summary": summary, "fluor_set": fluor_set,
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
    bars    = _bars_data(summary, clones, pal, fluor_set)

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

    return {
        "info": {
            "n_clones":      int(df_kin["Clone"].nunique()),
            "n_reps":        int(df_kin["Rep"].nunique()),
            "n_timepoints":  int(df_kin["t_hr"].nunique()),
            "n_rows":        int(len(df_kin)),
            "clones":        clones,
            "palette":       {str(c): pal[c] for c in clones},
            "active_fluor":  active_fluor,   # channels with data
            "enabled_fluor": enabled_fluor,  # channels enabled in UI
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
        "plots": {
            "scatter":      scatter,
            "lines":        lines,
            "bars":         bars,
            "correlations": corr,
        },
    }
