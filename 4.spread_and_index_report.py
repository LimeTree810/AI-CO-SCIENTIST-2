import argparse
import os
from typing import Dict, Tuple, Optional

import numpy as np
import pandas as pd
from scipy.spatial import distance

# Get script directory for resolving relative paths
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


CANON = ["Porosity", "Viscous_Resistance_1_m2", "Inertial_Resistance_1_m"]
ALIASES = {
    "Porosity": ["Porosity", "porosity", "epsilon", "eps"],
    "Viscous_Resistance_1_m2": ["Viscous_Resistance_1_m2", "inv_K_1_m2", "viscous_resistance", "viscous"],
    "Inertial_Resistance_1_m": ["Inertial_Resistance_1_m", "C2_1_m", "inertial_resistance", "inertial", "C2"],
}


def resolve_columns(df: pd.DataFrame) -> Dict[str, str]:
    cols = set(df.columns)
    mapping: Dict[str, str] = {}
    for canon, alias_list in ALIASES.items():
        found = None
        for a in alias_list:
            if a in cols:
                found = a
                break
        if found is None:
            raise ValueError(
                f"Missing required column for {canon}. Accepted: {alias_list}. Found: {list(df.columns)}"
            )
        mapping[canon] = found
    return mapping


def safe_log10(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    if np.any(x <= 0):
        min_pos = np.min(x[x > 0]) if np.any(x > 0) else 1.0
        x = np.where(x <= 0, min_pos * 1e-6, x)
    return np.log10(x)


def minmax_scale(x: np.ndarray) -> Tuple[np.ndarray, float, float]:
    x = np.asarray(x, dtype=float)
    lo = float(np.min(x))
    hi = float(np.max(x))
    if hi <= lo:
        return np.zeros_like(x), lo, hi
    return (x - lo) / (hi - lo), lo, hi


def spacing_metrics(U: np.ndarray) -> Dict[str, float]:
    if U.shape[0] < 2:
        return {"min_pairwise_dist": 0.0, "mean_nearest_neighbor_dist": 0.0}
    D = distance.pdist(U, metric="euclidean")
    Dsq = distance.squareform(D)
    np.fill_diagonal(Dsq, np.inf)
    return {
        "min_pairwise_dist": float(D.min()),
        "mean_nearest_neighbor_dist": float(Dsq.min(axis=1).mean()),
    }


def axis_coverage(u_sel: np.ndarray, u_full: np.ndarray) -> float:
    lo_s, hi_s = float(np.min(u_sel)), float(np.max(u_sel))
    lo_f, hi_f = float(np.min(u_full)), float(np.max(u_full))
    denom = (hi_f - lo_f)
    if denom <= 0:
        return 0.0
    return float((hi_s - lo_s) / denom)


def make_key(df: pd.DataFrame, cols, nd=6) -> pd.Series:
    return df[cols].round(nd).astype(str).agg('|'.join, axis=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sel", default="porous_LHS_100_projected.csv", help="Selected CSV (e.g., porous_LHS_100_projected.csv)")
    ap.add_argument("--full", default="2.porous_params_100k_full.csv", help="Full porous dataset CSV (e.g., porous_params_100k_full.csv)")
    ap.add_argument("--design", default="1.constrained_LHS_100k.csv", help="Design-space 100k CSV (e.g., 1.constrained_LHS_100k.csv)")
    ap.add_argument("--out_csv", default="4.selected_with_row_indices.csv")
    ap.add_argument("--out_txt", default="4.spread_summary.txt")
    ap.add_argument("--round_nd", type=int, default=10, help="Rounding digits for exact-match fallback")
    args = ap.parse_args()

    # Resolve file paths relative to script directory
    sel_path = os.path.join(SCRIPT_DIR, args.sel) if not os.path.isabs(args.sel) else args.sel
    full_path = os.path.join(SCRIPT_DIR, args.full) if not os.path.isabs(args.full) else args.full
    
    # Read CSV files with encoding support
    def read_csv_safe(path):
        try:
            return pd.read_csv(path, encoding='utf-8')
        except UnicodeDecodeError:
            try:
                return pd.read_csv(path, encoding='cp949')
            except:
                return pd.read_csv(path, encoding='latin1')
    
    sel = read_csv_safe(sel_path)
    full = read_csv_safe(full_path)

    sel_cols = resolve_columns(sel)
    full_cols = resolve_columns(full)

    # --- Build u-space (Porosity, log10 Viscous, log10 Inertial) ---
    P_full = full[full_cols["Porosity"]].astype(float).to_numpy()
    V_full = safe_log10(full[full_cols["Viscous_Resistance_1_m2"]].astype(float).to_numpy())
    I_full = safe_log10(full[full_cols["Inertial_Resistance_1_m"]].astype(float).to_numpy())

    P_sel = sel[sel_cols["Porosity"]].astype(float).to_numpy()
    V_sel = safe_log10(sel[sel_cols["Viscous_Resistance_1_m2"]].astype(float).to_numpy())
    I_sel = safe_log10(sel[sel_cols["Inertial_Resistance_1_m"]].astype(float).to_numpy())

    # scaled to [0,1] using full min/max
    Pn_full, Plo, Phi = minmax_scale(P_full)
    Vn_full, Vlo, Vhi = minmax_scale(V_full)
    In_full, Ilo, Ihi = minmax_scale(I_full)

    Pn_sel = (P_sel - Plo) / (Phi - Plo) if Phi > Plo else np.zeros_like(P_sel)
    Vn_sel = (V_sel - Vlo) / (Vhi - Vlo) if Vhi > Vlo else np.zeros_like(V_sel)
    In_sel = (I_sel - Ilo) / (Ihi - Ilo) if Ihi > Ilo else np.zeros_like(I_sel)
    U_sel = np.column_stack([Pn_sel, Vn_sel, In_sel])

    # --- Spread diagnostics (no stratification) ---
    sp = spacing_metrics(U_sel)
    cov_P = axis_coverage(P_sel, P_full)
    cov_V = axis_coverage(V_sel, V_full)
    cov_I = axis_coverage(I_sel, I_full)
    corr = np.corrcoef(np.column_stack([P_sel, V_sel, I_sel]).T) if len(P_sel) > 2 else np.eye(3)

    # --- Map to full dataset rows ---
    out = sel.copy()
    out["full_row_index"] = -1

    if "original_row_index" in out.columns:
        idx = out["original_row_index"].astype(int).to_numpy()
        ok = (idx >= 0) & (idx < len(full))
        out.loc[ok, "full_row_index"] = idx[ok]
        # optional sanity check: max absolute differences
        sub_full = full.loc[idx[ok], [full_cols["Porosity"], full_cols["Viscous_Resistance_1_m2"], full_cols["Inertial_Resistance_1_m"]]].reset_index(drop=True)
        sub_sel = out.loc[ok, [sel_cols["Porosity"], sel_cols["Viscous_Resistance_1_m2"], sel_cols["Inertial_Resistance_1_m"]]].reset_index(drop=True)
        dP = float((sub_sel[sel_cols["Porosity"]] - sub_full[full_cols["Porosity"]]).abs().max())
        dV = float((sub_sel[sel_cols["Viscous_Resistance_1_m2"]] - sub_full[full_cols["Viscous_Resistance_1_m2"]]).abs().max())
        dI = float((sub_sel[sel_cols["Inertial_Resistance_1_m"]] - sub_full[full_cols["Inertial_Resistance_1_m"]]).abs().max())
    else:
        # fallback: exact match join on porous columns after rounding
        nd = int(args.round_nd)
        full_key = make_key(full, [full_cols[c] for c in CANON], nd=nd)
        sel_key = make_key(out, [sel_cols[c] for c in CANON], nd=nd)
        key_to_idx = {}
        for i, k in enumerate(full_key):
            # keep first occurrence
            if k not in key_to_idx:
                key_to_idx[k] = i
        mapped = [key_to_idx.get(k, -1) for k in sel_key]
        out["full_row_index"] = mapped
        dP = dV = dI = float("nan")

    # --- Map to design file rows (if provided) ---
    out["design_row_index"] = -1
    design_ok = None
    missing_design = None

    if args.design is not None:
        design_path = os.path.join(SCRIPT_DIR, args.design) if not os.path.isabs(args.design) else args.design
        design = read_csv_safe(design_path)
        need = ["S1_mm", "fin_height_fh_mm", "fin_spacing_fs_mm"]
        if all(c in out.columns for c in need) and all(c in design.columns for c in need):
            sel_key = make_key(out, need, nd=6)
            des_key = make_key(design, need, nd=6)
            key_to_idx = {}
            for i, k in enumerate(des_key):
                if k not in key_to_idx:
                    key_to_idx[k] = i
            out["design_row_index"] = [key_to_idx.get(k, -1) for k in sel_key]
            missing_design = int((out["design_row_index"] < 0).sum())
            design_ok = (missing_design == 0)
        else:
            design_ok = None

    # Save mapping CSV
    out_csv_path = os.path.join(SCRIPT_DIR, args.out_csv) if not os.path.isabs(args.out_csv) else args.out_csv
    out_txt_path = os.path.join(SCRIPT_DIR, args.out_txt) if not os.path.isabs(args.out_txt) else args.out_txt
    
    # Convert indices to Excel row numbers (1-based, with header row)
    # 0-based index + 2 = Excel row number (1 for header + 1 for 0→1 conversion)
    if 'full_row_index' in out.columns:
        out['full_row_index'] = out['full_row_index'].apply(lambda x: x + 2 if x >= 0 else -1)
    
    if 'design_row_index' in out.columns:
        out['design_row_index'] = out['design_row_index'].apply(lambda x: x + 2 if x >= 0 else -1)
    
    if 'original_row_index' in out.columns:
        out['original_row_index'] = out['original_row_index'].apply(lambda x: x + 2 if x >= 0 else -1)
    
    # Reorder columns: move full_row_index and design_row_index to the front (after Sample_No if exists)
    cols = list(out.columns)
    priority_cols = []
    
    # First, add Sample_No if it exists
    if 'Sample_No' in cols:
        priority_cols.append('Sample_No')
        cols.remove('Sample_No')
    
    # Then add full_row_index and design_row_index
    if 'full_row_index' in cols:
        priority_cols.append('full_row_index')
        cols.remove('full_row_index')
    
    if 'design_row_index' in cols:
        priority_cols.append('design_row_index')
        cols.remove('design_row_index')
    
    # Add original_row_index if exists
    if 'original_row_index' in cols:
        priority_cols.append('original_row_index')
        cols.remove('original_row_index')
    
    # Reorder the dataframe
    out = out[priority_cols + cols]
    
    out.to_csv(out_csv_path, index=False, encoding='utf-8-sig')

    # Save summary
    with open(out_txt_path, "w", encoding="utf-8") as f:
        f.write("=== Spread diagnostics in scaled u-space ([0,1]^3) ===\n")
        for k, v in sp.items():
            f.write(f"{k}: {v}\n")
        f.write("\n=== Axis coverage ratios (relative to full-data range) ===\n")
        f.write(f"Porosity coverage: {cov_P}\n")
        f.write(f"log10(Viscous) coverage: {cov_V}\n")
        f.write(f"log10(Inertial) coverage: {cov_I}\n")
        f.write("\n=== Correlation matrix in u-space (Porosity, log10V, log10I) ===\n")
        for row in corr:
            f.write(" ".join([f"{x: .4f}" for x in row]) + "\n")
        f.write("\n=== Mapping checks ===\n")
        f.write(f"Mapped to full rows (count): {int((out['full_row_index']>=0).sum())}/{len(out)}\n")
        f.write(f"Max abs diffs vs full (if original_row_index used): dP={dP}, dV={dV}, dI={dI}\n")
        f.write(f"Mapped to design rows: {design_ok} (missing={missing_design})\n")

    print("=== Done ===")
    print("Wrote mapping CSV:", out_csv_path)
    print("Wrote summary TXT:", out_txt_path)
    print("Spread:", sp)
    print("Coverage ratios:", {"Porosity": cov_P, "log10V": cov_V, "log10I": cov_I})
    print("Design mapping ok:", design_ok, "missing:", missing_design)
    print("Full mapping count:", int((out["full_row_index"]>=0).sum()), "/", len(out))


if __name__ == "__main__":
    main()
