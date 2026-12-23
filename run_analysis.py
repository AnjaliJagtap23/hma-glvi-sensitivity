"""Recompute the GLVI study with the archived local inputs and compare the results."""

import argparse
import hashlib
import importlib.metadata as md
import itertools
import json
import os
import platform
from collections import Counter
from pathlib import Path

# Small matrix products are faster with a single BLAS thread.
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(name, "1")

ROOT = Path(__file__).resolve().parent


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--data-dir",
        type=Path,
        help="Path to the data folder in the complete S1 archive. Defaults to data/ alongside this script.",
    )
    ap.add_argument(
        "--joint",
        action="store_true",
        help="Also evaluate 20,000 joint draws per domain and category scheme.",
    )
    args = ap.parse_args()
    if not __debug__:
        ap.error("Use ordinary Python so that the data checks remain enabled. Remove -O or -OO.")
    folder = args.data_dir.expanduser().resolve() if args.data_dir is not None else ROOT / "data"
    if not folder.is_dir():
        if not args.joint and args.data_dir is None:
            from verify_release import main as verify

            print("No local source inventory. Checking the bundled results only.")
            verify()
            raise SystemExit(0)
        ap.error(
            "The original inputs are required. Use --data-dir with the data folder of the complete S1 archive. Use python verify_release.py to check the bundled results independently."
        )
    return args, folder


if __name__ == "__main__":
    args, DATA = parse_args()

import glvi_model as glvi
import numpy as np
import pandas as pd


def check_inputs(data):
    expected = json.loads((ROOT / "docs" / "input_checksums.json").read_text(encoding="utf-8"))
    for name, expected_digest in expected.items():
        path = data / name
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != expected_digest:
            raise ValueError(
                f"Missing or changed S1 input: {name}. Use the archived file with its original line endings."
            )
    print(f"Verified {len(expected)} inputs from Supplementary Material S1.", flush=True)


def compare_outputs(folder, joint):
    """Compare computed CSVs and numeric JSON values with all available reference results."""
    source = ROOT / "results"
    n = 0
    for path in sorted(source.rglob("*")):
        if not path.is_file() or path.name == "analysis_environment.json":
            continue
        if not joint and path.name.startswith(("bounded_", "dirichlet_", "joint_")):
            continue
        rel = path.relative_to(source)
        out = folder / rel
        if path.suffix == ".csv":
            a, b = (
                pd.read_csv(f, dtype={"source_feature_id": str}, float_precision="round_trip")
                for f in (path, out)
            )
            pd.testing.assert_frame_equal(
                a, b, rtol=1e-10, atol=1e-12, check_dtype=False, obj=str(rel)
            )
        elif path.suffix == ".json":
            a, b = (json.loads(f.read_text(encoding="utf-8")) for f in (path, out))
            if set(a) != set(b):
                raise ValueError(f"Fields differ in {rel}.")
            for field, v in a.items():
                if isinstance(v, float):
                    np.testing.assert_allclose(
                        v, b[field], rtol=1e-10, atol=1e-12, err_msg=f"{rel} / {field}"
                    )
                elif v != b[field]:
                    raise ValueError(f"Different {field} in {rel}.")
        else:
            continue
        n += 1
    print(f"Checked {n} reference result files against the new run.", flush=True)


def dump(name, value):
    glvi.save_json(OUT / name, value)


def csv(name, data):
    glvi.save_csv(data, OUT / name)


def geometry_checks(raw, attributed, data_dir):
    pairs = []
    excluded = []
    rows = []
    source = {}
    raw_keys = []
    provenance = json.loads(
        (data_dir / "provenance" / "Run_Provenance.json").read_text(encoding="utf-8")
    )
    assets = json.loads(
        (data_dir / "provenance" / "Source_Asset_Manifest.json").read_text(encoding="utf-8")
    )["assets"]
    assets = {int(i["asset_year"]): i for i in assets}
    for year in range(2008, 2018):
        snapshot = json.loads(
            (data_dir / f"snapshots/glacial_lakes_{year}.json").read_text(encoding="utf-8")
        )
        features = snapshot["features"]
        assert (
            snapshot["asset"] == assets[year]["asset"] == provenance["configured_assets"][str(year)]
        )
        assert snapshot["metadata"] == assets[year]["asset_metadata"]
        records = attributed[attributed.year.eq(year)].sort_values("source_position")
        assert len(records) == len(features) == assets[year]["source_feature_count"]
        assert records.source_asset.eq(snapshot["asset"]).all()
        assert records.source_feature_id.tolist() == [str(f["id"]) for f in features]
        for field in ["GL_ID", "GL_Type", "GL_SubR"]:
            assert records[field].tolist() == [f["properties"][field] for f in features]
        np.testing.assert_allclose(
            records[glvi.NUMERIC],
            [[f["properties"][field] for field in glvi.NUMERIC] for f in features],
            rtol=1e-12,
            atol=1e-7,
        )
        for feature, record in zip(features, records.itertuples(index=False), strict=True):
            geom = feature.get("geometry")
            g, geometry_key, status = glvi.normalized_geometry(geom)
            assert status == record.geometry_status
            if status != "valid":
                excluded.append(
                    {
                        "year": year,
                        "GL_ID": feature["properties"]["GL_ID"],
                        "geometry_status": status,
                    }
                )
                continue
            assert (
                geometry_key == record.geometry_key and g.is_valid and not g.is_empty and g.area > 0
            )
            key = (year, geometry_key)
            raw_keys.append(key)
            source[key] = g
        # The independent CSV export may use a different row order and coordinate precision.
        cols = ["GL_ID", "GL_Type", "GL_SubR", *glvi.NUMERIC]
        aa = raw[raw.year.eq(year)].sort_values(cols, kind="stable")[cols].reset_index(drop=True)
        bb = (
            attributed[attributed.year.eq(year)]
            .sort_values(cols, kind="stable")[cols]
            .reset_index(drop=True)
        )
        assert aa[cols[:3]].equals(bb[cols[:3]])
        np.testing.assert_allclose(aa[cols[3:]], bb[cols[3:]], rtol=1e-12, atol=1e-7)
    attributed_keys = [
        (int(r.year), r.geometry_key)
        for r in attributed.itertuples(index=False)
        if r.geometry_status == "valid"
    ]
    assert Counter(raw_keys) == Counter(attributed_keys)
    b = attributed[attributed.year.eq(2008)]
    assert b.GL_ID.value_counts().gt(1).sum() == 45
    for label, g in b.groupby("GL_ID", sort=True):
        if len(g) < 2:
            continue
        for a, z in itertools.combinations(g.itertuples(index=False), 2):
            ga = source[(int(a.year), a.geometry_key)]
            gz = source[(int(z.year), z.geometry_key)]
            pairs.append(
                {
                    "GL_ID": label,
                    "record_id_1": a.record_id,
                    "record_id_2": z.record_id,
                    "equal_geometry": bool(ga.equals(gz)),
                    "disjoint": bool(ga.disjoint(gz)),
                    "touches": bool(ga.touches(gz)),
                    "intersection_area_degrees2": ga.intersection(gz).area,
                }
            )
    pairdf = pd.DataFrame(pairs)
    assert len(pairdf) == 52 and not pairdf.equal_geometry.any()
    assert pairdf.disjoint.sum() == 34 and pairdf.touches.sum() == 18
    assert pairdf.intersection_area_degrees2.eq(0).all()
    csv("records/repeated_label_geometry_pairs.csv", pairdf)
    csv("records/excluded_nonpolygon_records.csv", pd.DataFrame(excluded))
    for year, g in attributed.groupby("year"):
        rows.append(
            {
                "year": int(year),
                "source_records": len(g),
                "polygon_records": int(g.geometry_status.eq("valid").sum()),
                "distinct_GL_ID": g.GL_ID.nunique(),
            }
        )
    csv("annual_inventory_counts.csv", pd.DataFrame(rows))


def main(args, data_dir):
    global OUT
    check_inputs(data_dir)
    OUT = ROOT / "reproduced" / ("joint" if args.joint else "basic")
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "records").mkdir(exist_ok=True)
    raw = pd.read_csv(data_dir / "annual_feature_records.csv", dtype={"source_feature_id": str})
    data = pd.read_csv(data_dir / "source_record_attributes.csv", dtype={"source_feature_id": str})
    assert len(data) == len(raw) == 20683
    geometry_checks(raw, data, data_dir)
    assert not data.source_year_conflict.any()
    print("Inventory checked. Found 20,683 source rows and 20,681 valid polygons.", flush=True)
    valid = data[data.geometry_status.eq("valid")].copy()
    assert len(valid) == 20681
    base = valid[valid.year.eq(2008)].copy()
    base["lake_year_id"] = "LY2008_" + base.geometry_key
    assert (
        len(base) == 2079 and base.GL_ID.nunique() == 2031 and base.lake_year_id.nunique() == 2079
    )
    assert base.legacy_type_score.eq(0.5).all()
    assert base.legacy_type_default.all() and base.GL_SubR.nunique() == 9
    labels = base.GL_Type.map(glvi.clean_label)
    np.testing.assert_array_equal(labels.map(glvi.TYPE_CONTACT), base.contact_proxy)
    np.testing.assert_array_equal(
        base.GL_Type.map(glvi.LEGACY_TYPE).fillna(0.5), base.legacy_type_score
    )
    categories = (
        base.groupby(["GL_Type", "contact_proxy"], dropna=False)
        .size()
        .rename("polygon_records")
        .reset_index()
    )
    csv("type_mapping.csv", categories)
    assert categories.polygon_records.sum() == 2079 and base.contact_proxy.notna().all()
    corr, vif = glvi.redundancy_tables(base)
    corr.to_csv(OUT / "spearman_correlations.csv")
    csv("predictor_vif.csv", vif)
    volume, residuals = glvi.volume_diagnostics(valid)
    assert volume["n_positive_lake_year_observations"] == 20681
    assert volume["candidate_match_fraction"] == 1.0
    dump("volume_diagnostics.json", volume)
    csv("records/area_volume_residuals.csv", residuals)
    bymode = {}
    static = []
    joint = []
    for mode in ["legacy", "type_free", "contact_proxy"]:
        folder = OUT / mode
        folder.mkdir(exist_ok=True)
        record_dir = OUT / "records" / mode
        record_dir.mkdir(exist_ok=True)
        print(f"Running {mode}...", flush=True)
        d, X, w, bounds = glvi.components(base, mode)
        assert len(d) == 2079
        reference = X @ w
        d["GLVI"] = reference
        d["class_code"] = glvi.band_codes(reference)
        d["implemented_class"] = np.asarray(glvi.CLASS_LABELS)[d.class_code]
        d["rank"] = glvi.ranks(reference)
        d.sort_values(["GLVI", "lake_year_id"], ascending=[False, True]).to_csv(
            record_dir / "baseline_rankings.csv", index=False
        )
        glvi.class_table(d, reference).to_csv(folder / "class_distribution.csv", index=False)
        for name, z in glvi.scenarios(w).items():
            static.append(
                {
                    "scheme": mode,
                    "scenario": name,
                    **glvi.metrics(reference, X @ z, d.lake_year_id),
                    **dict(zip(glvi.COMPONENTS, z)),
                }
            )
        bymode[mode] = (d, X, w, bounds)
        if args.joint:
            for domain in ["bounded", "dirichlet"]:
                q, _, _ = glvi.joint_weights(
                    X,
                    d.lake_year_id.to_numpy(),
                    w,
                    domain,
                    folder,
                    record_dir,
                    n_draws=10000,
                    n_check=20000,
                    seed=42,
                )
                q["scheme"] = mode
                joint.append(q)
    csv("local_and_structural_sensitivity.csv", pd.DataFrame(static))
    if joint:
        csv("joint_weight_summary.csv", pd.concat(joint, ignore_index=True))
    comparison = []
    ld, LX, lw, bounds = bymode["legacy"]
    for mode in ["type_free", "contact_proxy"]:
        d, X, w, _ = bymode[mode]
        assert d.lake_year_id.equals(ld.lake_year_id)
        if mode == "type_free":
            np.testing.assert_allclose(LX @ lw, 0.85 * (X @ w) + 0.075, rtol=1e-12, atol=1e-15)
            cuts = (np.array([0.2, 0.4, 0.6, 0.8]) - 0.075) / 0.85
            np.testing.assert_array_equal(
                np.searchsorted(cuts, X @ w, side="right"), glvi.band_codes(LX @ lw)
            )
        comparison.append({"alternative": mode, **glvi.metrics(LX @ lw, X @ w, d.lake_year_id)})
    csv("type_scheme_comparison.csv", pd.DataFrame(comparison))
    selections = []
    for rule in ["first_exported_record", "minimum_area", "maximum_area"]:
        cols = (
            ["source_position", "record_id"]
            if rule.startswith("first")
            else ["area_m2", "record_id"]
        )
        ascending = [True, True] if rule != "maximum_area" else [False, True]
        subset = base.sort_values(cols, ascending=ascending, kind="stable").drop_duplicates(
            "GL_ID", keep="first"
        )
        assert len(subset) == 2031
        for mode in ["legacy", "type_free", "contact_proxy"]:
            d, X, w, b = glvi.components(subset, mode)
            _, _, _, bfull = bymode[mode]
            assert b == bfull and len(d) == 2031
            full, fx, fw, _ = bymode[mode]
            initial = set(
                full.iloc[glvi.ordered_indices(fx @ fw, full.lake_year_id)[:20]].lake_year_id
            )
            if mode == "type_free":
                assert len(initial.intersection(d.lake_year_id)) == (
                    17 if rule == "minimum_area" else 20
                )
            for scenario in ["one_size_term_fixed_size_budget", "original_remove_VP_renormalize"]:
                z = glvi.scenarios(w)[scenario]
                selections.append(
                    {
                        "selection_rule": rule,
                        "scheme": mode,
                        "scenario": scenario,
                        "retained_polygon_records": len(d),
                        "removed_polygon_records": 48,
                        "normalization_bounds_changed": False,
                        **glvi.metrics(X @ w, X @ z, d.lake_year_id),
                    }
                )
    csv("identifier_selection_sensitivity.csv", pd.DataFrame(selections))
    # Verify the original three temporal examples without asserting a longitudinal lake identity.
    examples = []
    example_ids = pd.read_csv(data_dir / "table4_labels.csv")["GL_ID"]
    assert len(example_ids) == example_ids.nunique() == 3
    for label in example_ids:
        g = valid[valid.GL_ID.eq(label)].copy()
        # Preserve the original large-polygon example where its baseline label is repeated.
        first = g[g.year.eq(2008)].sort_values("area_m2", ascending=False).iloc[0]
        last = g[g.year.eq(2017)].sort_values("area_m2", ascending=False).iloc[0]
        examples.append(
            {
                "GL_ID": label,
                "baseline_records_with_label": len(g[g.year.eq(2008)]),
                "area_2008_km2": first.area_m2 / 1e6,
                "area_2017_km2": last.area_m2 / 1e6,
                "area_change_pct": 100 * (last.area_m2 / first.area_m2 - 1),
                "volume_2008_million_m3": first.volume_m3 / 1e6,
                "volume_2017_million_m3": last.volume_m3 / 1e6,
                "volume_change_pct": 100 * (last.volume_m3 / first.volume_m3 - 1),
                "physical_identity_across_years_verified": False,
            }
        )
    csv("records/temporal_example_endpoint_check.csv", pd.DataFrame(examples))

    dump(
        "analysis_environment.json",
        {
            "python": platform.python_version(),
            **{x: md.version(x) for x in ["numpy", "pandas", "scipy", "shapely"]},
            "independent_event_validation": False,
            "joint_seed": 42 if args.joint else None,
            "joint_draws_per_domain": 20000 if args.joint else 0,
            "joint_recomputed_this_invocation": args.joint,
        },
    )
    compare_outputs(OUT, args.joint)
    print(f"Analysis complete. New results are in {OUT}", flush=True)


if __name__ == "__main__":
    main(args, DATA)
