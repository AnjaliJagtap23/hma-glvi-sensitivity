"""Check archived GLVI results with the Python standard library, without the source inventory."""

import csv
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
COUNTS = {
    "legacy": [245, 1821, 11, 2, 0],
    "type_free": [687, 1382, 7, 3, 0],
    "contact_proxy": [767, 1255, 54, 3, 0],
}
METRICS = (
    "spearman_rho",
    "same_band_pct",
    "median_absolute_rank_change",
    "top10_overlap_pct",
    "top20_overlap_pct",
    "top50_overlap_pct",
)


def require(cond, message):
    if not cond:
        raise ValueError(message)


def close(a, b, name):
    require(
        math.isclose(float(a), float(b), rel_tol=1e-10, abs_tol=1e-12),
        f"{name}: {a} differs from {b}",
    )


def read_rows(name):
    with (RESULTS / name).open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream)


def check_files():
    lines = (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    require(len(lines) > 0, "Empty checksum list")
    for line in lines:
        expected, name = line.split("  ", 1)
        p = (ROOT / name).resolve()
        require(p.is_relative_to(ROOT) and p.is_file(), f"Missing file: {name}")
        with p.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        require(digest == expected, f"Changed file: {name}")
    print(f"Integrity checks passed for {len(lines)} files.")


def check_baseline():
    inventory = list(read_rows("annual_inventory_counts.csv"))
    require(
        [int(i["year"]) for i in inventory] == list(range(2008, 2018)), "Unexpected inventory years"
    )
    require(sum(int(i["source_records"]) for i in inventory) == 20683, "Source count")
    require(sum(int(i["polygon_records"]) for i in inventory) == 20681, "Polygon count")
    require(int(inventory[0]["distinct_GL_ID"]) == 2031, "Baseline label count")
    for scheme, expected in COUNTS.items():
        rows = list(read_rows(f"{scheme}/class_distribution.csv"))
        require(
            [int(r["n_lake_year_observations"]) for r in rows] == expected,
            f"Class counts for {scheme}",
        )
        for r, n in zip(rows, expected, strict=True):
            close(r["percentage"], 100 * n / 2079, "Class percentage")
    diagnostics = json.loads((RESULTS / "volume_diagnostics.json").read_text(encoding="utf-8"))
    require(
        diagnostics["n_positive_lake_year_observations"] == 20681
        and diagnostics["candidate_match_fraction"] == 1,
        "Volume diagnostic",
    )
    require(diagnostics["candidate_max_abs_relative_residual"] < 6e-16, "Formula residual")
    corr = list(read_rows("spearman_correlations.csv"))
    area = next(r for r in corr if r[""] == "area_m2")
    close(area["volume_m3"], 1, "Area and volume")
    close(area["GL_Peri"], 0.9301228727961163, "Area and perimeter")
    scenarios = {
        (r["scheme"], r["scenario"]): r for r in read_rows("local_and_structural_sensitivity.csv")
    }
    require(len(scenarios) == 52, "Expected all 52 reference and alternative rows")
    for (scheme, _), row in scenarios.items():
        close(sum(float(row[k]) for k in "VAEDPT"), 1, "Weight sum")
        close(float(row["top20_overlap_n"]) * 5, row["top20_overlap_pct"], "Top-20 overlap")
    for scenario, agreement, shared in [
        ("original_remove_VP_renormalize", 45.695, 12),
        ("one_size_term_fixed_size_budget", 99.182, 18),
    ]:
        row = scenarios["legacy", scenario]
        require(
            round(float(row["same_band_pct"]), 3) == agreement
            and int(row["top20_overlap_n"]) == shared,
            scenario,
        )
    print(
        "Baseline verified. The two size-weight tests retained 12 and 18 of the benchmark top 20."
    )


def quantile(ordered, probability):
    position = (len(ordered) - 1) * probability
    i = int(position)
    return ordered[i] + (position - i) * (ordered[math.ceil(position)] - ordered[i])


def check_joint():
    pooled = {
        (r["scheme"], r["experiment"], int(r["n_draws"]), r["metric"]): r
        for r in read_rows("joint_weight_summary.csv")
    }
    require(len(pooled) == 72, "Expected 72 joint summary rows")
    for scheme in COUNTS:
        for domain in ("bounded", "dirichlet"):
            name = f"{scheme}/{domain}"
            metrics = {k: [] for k in METRICS}
            pairs = zip(
                read_rows(f"{name}_weight_draws.csv"),
                read_rows(f"{name}_metrics_per_draw.csv"),
                strict=True,
            )
            for draw, (w, r) in enumerate(pairs, start=1):
                require(draw == int(r["draw"]), f"Unexpected draw number in {name}")
                weights = [float(w[k]) for k in "VAEDPT"]
                close(sum(weights), 1, f"Weight sum for {name}")
                require(
                    min(weights) >= 0 and (scheme != "type_free" or weights[-1] == 0),
                    f"Invalid weights in {name}",
                )
                for k in METRICS:
                    metrics[k].append(float(r[k]))
            require(len(metrics["spearman_rho"]) == 20000, f"Expected 20,000 draws in {name}")
            local = {
                (int(r["n_draws"]), r["metric"]): r
                for r in read_rows(f"{name}_ensemble_summary.csv")
            }
            for n in (10000, 20000):
                for key, values in metrics.items():
                    ordered = sorted(values[:n])
                    for stat, p in [("p05", 0.05), ("median", 0.5), ("p95", 0.95)]:
                        value = quantile(ordered, p)
                        close(value, local[n, key][stat], f"{name} {key} {stat}")
                        close(value, pooled[scheme, domain, n, key][stat], f"{name} summary")
            print(
                f"{name} passed. Median top-20 overlap over 20,000 draws was {float(local[20000, 'top20_overlap_pct']['median']):g}%."
            )
    print(
        "Verified 120,000 weight evaluations and 216 summary values, including the 10,000-draw prefixes."
    )


def main():
    check_files()
    check_baseline()
    check_joint()
    print(
        "These checks use the archived results. Recomputing the GLVI from source records requires the complete S1 inputs."
    )


if __name__ == "__main__":
    main()
