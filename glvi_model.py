"""Glacial Lake Vulnerability Index (GLVI) calculations for the High Mountain Asia project subset.

The three categorical schemes share the same 2008 observations. Joint experiments
perturb the weights only. These functions do not estimate outburst probability.
"""

import hashlib
import json
import re
import unicodedata
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from shapely import normalize, to_wkb
from shapely.geometry import shape

NUMERIC = ["area_m2", "volume_m3", "GL_Elev", "Distance", "GL_Peri"]

COMPONENTS = ["V", "A", "E", "D", "P", "T"]

REFERENCE = np.array([0.25, 0.20, 0.15, 0.15, 0.10, 0.15])

BANDS = ["Band 1", "Band 2", "Band 3", "Band 4", "Band 5"]

CLASS_LABELS = ["Very Low", "Low", "Moderate", "High", "Very High"]

TYPE_CONTACT = {
    "proglacial lake": 1.0,
    "supraglacial lake": 1.0,
    "ice marginal lake": 1.0,
    "unconnected glacial lake": 0.0,
}

LEGACY_TYPE = {
    "Moraine-Dammed": 1.0,
    "Ice-Dammed": 0.9,
    "Landslide-Dammed": 0.7,
    "Bedrock-Dammed": 0.3,
    "Unknown": 0.5,
}


def clean_label(value):
    if value is None or pd.isna(value):
        return ""
    s = unicodedata.normalize("NFKC", str(value)).strip().lower()
    s = re.sub(r"[-_\u2010-\u2015]+", " ", s)
    return re.sub(r"\s+", " ", s)


def json_safe(obj):
    if isinstance(obj, dict):
        return {str(k): json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (tuple, list, np.ndarray)):
        return [json_safe(x) for x in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (float, np.floating)):
        return float(obj) if np.isfinite(obj) else None
    if obj is pd.NA:
        return None
    if isinstance(obj, Path):
        return str(obj)
    return obj


def save_json(path, obj):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(json_safe(obj), indent=2, allow_nan=False), encoding="utf-8")


def save_csv(df, path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False, lineterminator="\n")


def normalized_geometry(geometry):
    if not geometry:
        return None, None, "missing_geometry"
    try:
        g = shape(geometry)
        if g.is_empty or g.geom_type not in ("Polygon", "MultiPolygon"):
            return None, None, "not_a_lake_polygon"
        if not g.is_valid:
            return None, None, "invalid_geometry_no_automatic_repair"
        if len(g.bounds) != 4 or not all(np.isfinite(g.bounds)):
            return None, None, "invalid_bounds"
        if not (
            -180 <= g.bounds[0] <= g.bounds[2] <= 180 and -90 <= g.bounds[1] <= g.bounds[3] <= 90
        ):
            return None, None, "not_wgs84_lonlat"
        g = normalize(g)
        key = hashlib.sha256(to_wkb(g, byte_order=1)).hexdigest()
        return g, key, "valid"
    except (ValueError, TypeError, KeyError) as exc:
        return None, None, "unreadable_geometry_" + type(exc).__name__


def components(df, mode, bounds=None):
    if mode not in ("legacy", "type_free", "contact_proxy"):
        raise ValueError("Unknown categorical scheme.")
    good = np.isfinite(df[NUMERIC].to_numpy(float)).all(axis=1)
    good &= (
        (df.area_m2 > 0)
        & (df.volume_m3 > 0)
        & (df.GL_Peri > 0)
        & (df.GL_Elev > 0)
        & (df.Distance >= 0)
    )
    if mode == "contact_proxy":
        good &= df.contact_proxy.notna()
    d = df.loc[good].copy().sort_values("lake_year_id", kind="stable").reset_index(drop=True)
    if len(d) < 3:
        raise ValueError(f"{mode}: fewer than three complete, valid polygon observations.")
    b = dict(bounds or {k: (float(d[k].min()), float(d[k].max())) for k in NUMERIC})
    X = np.empty((len(d), 6), dtype=float)
    for j, (col, inverse) in enumerate(
        [
            ("volume_m3", False),
            ("area_m2", False),
            ("GL_Elev", True),
            ("Distance", True),
            ("GL_Peri", False),
        ]
    ):
        lo, hi = b[col]
        if hi == lo:
            # Retain the original handling of a constant predictor.
            X[:, j] = 1.0 if mode == "legacy" and inverse else 0.0
        else:
            z = (d[col].to_numpy(float) - lo) / (hi - lo)
            # Use the same bounds within a comparison.
            X[:, j] = 1 - z if inverse else z
    X[:, 5] = (
        d.legacy_type_score
        if mode == "legacy"
        else d.contact_proxy
        if mode == "contact_proxy"
        else 0.0
    )
    w = REFERENCE.copy()
    if mode == "type_free":
        w[5] = 0.0
        w /= w.sum()
    return d, X, w, b


def band_codes(score):
    a = np.asarray(score, dtype=float)
    out = np.full(a.shape, -1, dtype=int)
    finite = np.isfinite(a)
    out[finite] = np.searchsorted([0.2, 0.4, 0.6, 0.8], a[finite], side="right")
    return out


def ranks(score):
    return rankdata(-np.asarray(score), method="average")


def ordered_indices(score, ids):
    return np.lexsort((np.asarray(ids, dtype=str), -np.asarray(score, dtype=float)))


def metrics(reference, alternative, ids, ks=(10, 20, 50)):
    a, b = np.asarray(reference, float), np.asarray(alternative, float)
    if a.shape != b.shape or len(a) != len(ids) or not np.isfinite([a, b]).all():
        raise ValueError("Metrics require the same finite observations in the same order.")
    r0, r1 = ranks(a), ranks(b)
    rho = float(np.corrcoef(r0, r1)[0, 1]) if np.std(r0) and np.std(r1) else np.nan
    o0, o1 = ordered_indices(a, ids), ordered_indices(b, ids)
    m = {
        "n_comparison_observations": len(a),
        "spearman_rho": rho,
        "median_absolute_rank_change": float(np.median(np.abs(r0 - r1))),
        "same_band_pct": float(100 * np.mean(band_codes(a) == band_codes(b))),
    }
    for k in ks:
        actual = min(k, len(a))
        common = len(set(o0[:actual]) & set(o1[:actual]))
        m.update(
            {
                f"top{k}_actual_k": actual,
                f"top{k}_overlap_n": common,
                f"top{k}_overlap_pct": 100 * common / actual,
                f"top{k}_alternative_boundary_ties": int(np.sum(b == b[o1[actual - 1]])),
            }
        )
    return m


def scenarios(w):
    out = {"reference": w.copy()}
    active = w > 0
    out["equal_active_weights"] = active.astype(float) / active.sum()
    for i in np.flatnonzero(active):
        for fac in (0.8, 1.2):
            z = w.copy()
            z[i] *= fac
            z /= z.sum()
            out[f"OAT_{COMPONENTS[i]}_{round(100 * (fac - 1)):+d}pct"] = z
    for name, removed, transfer in [
        ("remove_V_transfer_to_A", [0], True),
        ("remove_P_transfer_to_A", [4], True),
        ("one_size_term_fixed_size_budget", [0, 4], True),
        ("original_remove_VP_renormalize", [0, 4], False),
    ]:
        z = w.copy()
        if transfer:
            z[1] += z[removed].sum()
        z[removed] = 0.0
        z /= z.sum()
        out[name] = z
    return out


def class_table(df, score):
    band = band_codes(score)
    rows = []
    for i, label in enumerate(BANDS):
        idx = band == i
        rows.append(
            {
                "screening_band": label,
                "n_lake_year_observations": int(idx.sum()),
                "percentage": 100 * idx.mean(),
                "sum_area_km2": float(df.loc[idx, "area_m2"].sum() / 1e6),
                "mean_score": float(np.mean(score[idx])) if idx.any() else np.nan,
            }
        )
    if sum(r["n_lake_year_observations"] for r in rows) != len(df):
        raise AssertionError("Unscored observations entered class totals.")
    return pd.DataFrame(rows)


def redundancy_tables(df):
    vals = df[NUMERIC].copy()
    corr = vals.corr(method="spearman")
    log = vals.copy()
    for c in ["area_m2", "volume_m3", "GL_Peri"]:
        log[c] = np.log(log[c].where(log[c] > 0))
    log = log.replace([np.inf, -np.inf], np.nan).dropna()
    variable = log.std(ddof=0) > 0
    z = (
        (log.loc[:, variable] - log.loc[:, variable].mean()) / log.loc[:, variable].std(ddof=0)
    ).to_numpy(float)
    rows = []
    for j, c in enumerate(log.loc[:, variable].columns):
        other = np.column_stack([np.ones(len(z)), np.delete(z, j, axis=1)])
        residual = z[:, j] - other @ np.linalg.lstsq(other, z[:, j], rcond=None)[0]
        r2 = 1 - np.sum(residual**2) / np.sum((z[:, j] - z[:, j].mean()) ** 2)
        rows.append(
            {
                "variable": c,
                "n_complete_records": len(log),
                "VIF": np.inf if 1 - r2 < 1e-12 else 1 / (1 - r2),
            }
        )
    for c in log.columns[~variable]:
        rows.append(
            {
                "variable": c,
                "n_complete_records": len(log),
                "VIF": np.nan,
                "note": "constant predictor; VIF undefined",
            }
        )
    return corr, pd.DataFrame(rows)


def volume_diagnostics(df, rtol=1e-10, atol=1e-6):
    d = df.loc[
        np.isfinite(df[["area_m2", "volume_m3"]]).all(axis=1)
        & (df.area_m2 > 0)
        & (df.volume_m3 > 0),
        ["record_id", "GL_ID", "year", "area_m2", "volume_m3"],
    ].copy()
    if len(d) < 3 or d.area_m2.nunique() < 2:
        raise ValueError("Insufficient positive area-volume variation.")
    x, y = np.log(d.area_m2.to_numpy()), np.log(d.volume_m3.to_numpy())
    design = np.column_stack([np.ones(len(x)), x])
    coef = np.linalg.lstsq(design, y, rcond=None)[0]
    residual = y - design @ coef
    sst = np.sum((y - y.mean()) ** 2)
    d["candidate_volume_m3"] = 0.104 * d.area_m2**1.42
    d["candidate_residual_m3"] = d.volume_m3 - d.candidate_volume_m3
    d["candidate_relative_residual"] = d.candidate_residual_m3 / d.volume_m3
    d["matches_candidate_at_numerical_tolerance"] = np.isclose(
        d.volume_m3, d.candidate_volume_m3, rtol=rtol, atol=atol
    )
    summary = {
        "n_positive_lake_year_observations": len(d),
        "n_distinct_source_GL_ID_labels": d.loc[d.GL_ID.ne(""), "GL_ID"].nunique(),
        "fitted_coefficient_A_m2_V_m3": float(np.exp(coef[0])),
        "fitted_exponent": float(coef[1]),
        "fitted_coefficient_A_km2_V_million_m3": float(np.exp(coef[0]) * 1e6 ** coef[1] / 1e6),
        "descriptive_log_R2": float(1 - np.sum(residual**2) / sst) if sst else np.nan,
        "descriptive_log_RMSE": float(np.sqrt(np.mean(residual**2))),
        "candidate_equation": "V_m3=0.104*A_m2**1.42; candidate only, not documented provenance",
        "candidate_max_abs_relative_residual": float(d.candidate_relative_residual.abs().max()),
        "candidate_match_fraction": float(d.matches_candidate_at_numerical_tolerance.mean()),
        "numeric_rtol": rtol,
        "numeric_atol_m3": atol,
        "interpretation": "dependency and formula reproduction; no independent bathymetry or inferential CI",
    }
    return summary, d


def joint_weights(
    X, ids, w, mode, outdir, record_dir, n_draws=10000, n_check=20000, seed=42, batch_size=128
):
    """Joint uncertainty, deterministic ID tie-breaking and matched prefix convergence.

    Store ranks in a temporary disk array. Observations are fixed across draws.
    Dirichlet is a broad stress domain; multiplier bounds apply before normalization.
    """
    if n_draws < 2 or n_check < n_draws or batch_size < 1:
        raise ValueError("Need n_check >= n_draws >= 2 and a positive batch size.")
    X = np.asarray(X, float)
    ids = np.asarray(ids, str)
    if len(set(ids)) != len(ids):
        raise ValueError("Joint comparisons require unique lake-year IDs.")
    sort = np.argsort(ids, kind="stable")
    X = X[sort]
    ids = ids[sort]
    w = np.asarray(w, float)
    active = np.flatnonzero(w > 0)
    rng = np.random.default_rng(seed)
    W = np.zeros((n_check, len(w)))
    if mode == "bounded":
        W[:, active] = rng.uniform(0.5, 1.5, (n_check, len(active))) * w[active]
        W /= W.sum(axis=1, keepdims=True)
    elif mode == "dirichlet":
        W[:, active] = rng.dirichlet(np.ones(len(active)), size=n_check)
    else:
        raise ValueError("Unknown joint weight experiment.")
    folder = Path(outdir)
    folder.mkdir(parents=True, exist_ok=True)
    record_dir = Path(record_dir)
    record_dir.mkdir(parents=True, exist_ok=True)
    save_csv(pd.DataFrame(W, columns=COMPONENTS), folder / f"{mode}_weight_draws.csv")
    r0 = ranks(X @ w)
    centered = r0 - r0.mean()
    norm = np.linalg.norm(centered)
    base_codes = band_codes(X @ w)
    n = len(X)
    base_order = np.argsort(-(X @ w), kind="stable")
    refsets = {k: set(base_order[: min(k, n)]) for k in (10, 20, 50)}
    tmp = folder / f"_{mode}_rank_cache.dat"
    rankcache = np.memmap(tmp, dtype="float32", mode="w+", shape=(n_check, n))
    rows = []
    freq_full = np.zeros(n)
    freq_main = np.zeros(n)
    for start in range(0, n_check, batch_size):
        stop = min(start + batch_size, n_check)
        scores = W[start:stop] @ X.T
        R = rankdata(-scores, axis=1, method="average")
        rankcache[start:stop] = R
        C = R - R.mean(axis=1, keepdims=True)
        den = np.linalg.norm(C, axis=1) * norm
        rho = np.divide(C @ centered, den, out=np.full(len(C), np.nan), where=den > 0)
        order = np.argsort(-scores, axis=1, kind="stable")
        for j in range(stop - start):
            row = {
                "draw": start + j + 1,
                "spearman_rho": rho[j],
                "same_band_pct": 100 * np.mean(band_codes(scores[j]) == base_codes),
                "median_absolute_rank_change": np.median(np.abs(R[j] - r0)),
            }
            for k in (10, 20, 50):
                kk = min(k, n)
                row[f"top{k}_actual_k"] = kk
                row[f"top{k}_overlap_pct"] = 100 * len(refsets[k] & set(order[j, :kk])) / kk
            rows.append(row)
            freq_full[order[j, : min(20, n)]] += 1
            if start + j < n_draws:
                freq_main[order[j, : min(20, n)]] += 1
        if stop % 2048 == 0 or stop == n_check:
            print(f"  {mode}: {stop:,}/{n_check:,} joint weight draws evaluated")
    M = pd.DataFrame(rows)
    save_csv(M, folder / f"{mode}_metrics_per_draw.csv")
    quant = []
    metriccols = [
        "spearman_rho",
        "same_band_pct",
        "median_absolute_rank_change",
        "top10_overlap_pct",
        "top20_overlap_pct",
        "top50_overlap_pct",
    ]
    for count in dict.fromkeys([n_draws, n_check]):
        for c in metriccols:
            q = M[c].iloc[:count].quantile([0.05, 0.5, 0.95])
            quant.append(
                {
                    "experiment": mode,
                    "n_draws": count,
                    "metric": c,
                    "p05": q.iloc[0],
                    "median": q.iloc[1],
                    "p95": q.iloc[2],
                }
            )
    Q = pd.DataFrame(quant)
    save_csv(Q, folder / f"{mode}_ensemble_summary.csv")
    rank_lo, rank_med, rank_hi = np.quantile(rankcache, [0.05, 0.5, 0.95], axis=0)
    F = pd.DataFrame(
        {
            "lake_year_id": ids,
            "top20_selection_frequency": freq_full / n_check,
            "top20_frequency_first_main_draws": freq_main / n_draws,
            "rank_p05": rank_lo,
            "rank_median": rank_med,
            "rank_p95": rank_hi,
        }
    )
    save_csv(F, record_dir / f"{mode}_rank_stability.csv")
    save_json(
        folder / f"{mode}_convergence.json",
        {
            "main_draws": n_draws,
            "check_draws": n_check,
            "max_abs_top20_frequency_change": float(
                np.max(np.abs(freq_full / n_check - freq_main / n_draws))
            ),
            "interpretation": "Compare ensemble quantiles and frequency changes; no automatic claim of convergence.",
            "tie_policy": "descending score then lake_year_id ascending; average ranks for correlations",
            "not_event_probabilities": True,
        },
    )
    del rankcache
    tmp.unlink()
    return Q, F, M
