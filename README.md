# Glacial-lake screening in a High Mountain Asia project subset

**Supplementary Material S1**  ·  NEPT manuscript B-4468  ·  2008–2017

*Predictor Redundancy and Structural Sensitivity in a Heuristic Glacial-Lake Susceptibility Index for a High Mountain Asia Project Subset*

Sonali P. Kadam, Anjali A. Jagtap, Kanchan Warke, Ashwini Sengar, Kavita S. Sawant and Anjali P. Kadam

**Complete research archive.** This copy contains source geometry, inventory exports and individual rankings. Keep it private until permission to redistribute the source records is confirmed. The separate `hma-glvi-sensitivity` package contains the code, figures and summary results for public sharing.

## How much does the top 20 change?

The original Glacial Lake Vulnerability Index (GLVI) assigns 55% of its weight to area, reported volume and perimeter. The study tests what happens when area alone represents size. Both comparisons use the same 2,079 baseline polygons.

| Treatment of volume and perimeter | Class agreement | Shared records in the top 20 |
| --- | ---: | ---: |
| Remove both and renormalize all remaining weights | 45.695% | 12 of 20 (60%) |
| Transfer both weights to area, preserving the total size weight | 99.182% | 18 of 20 (90%) |

These results show how weight redistribution affects the screening list. The inventory includes 20,681 valid polygon observations across ten years. Repeated labels can refer to different polygons. The study does not estimate the probability of a glacial lake outburst flood.

[Structural comparisons](results/local_and_structural_sensitivity.csv) · [Joint weight experiments](results/joint_weight_summary.csv) · [Methods, figures and file guide](docs/analysis_guide.md)

## Check the archived results

Run this command from the folder containing this README with Python 3.12. It uses only the Python standard library.

```bash
python verify_release.py
```

The check verifies the [file hashes](SHA256SUMS), tests the baseline counts and recalculates the 5th, 50th and 95th percentiles from the archived metrics for six experiments. Each experiment includes 20,000 weight evaluations and a check of the first 10,000.

## Reproduce the analysis offline

The archive includes all 14 study inputs and the three source labels for Table 4. Use a Python 3.12 environment. Install the pinned dependencies once, then run either the basic analysis or the full analysis with both weight experiments.

```bash
python -m pip install -r requirements.txt
python run_analysis.py
python run_analysis.py --joint
```

The full command also covers the basic checks. The [runner](run_analysis.py) validates the [input files](docs/input_checksums.json), calls the [GLVI calculations](glvi_model.py) and compares the new output with the archived values. It leaves the reference results untouched. New files go to `reproduced/basic/` or `reproduced/joint/`.

| Detailed evidence | File |
| --- | --- |
| Inventory sources and export history | [Asset manifest](data/provenance/Source_Asset_Manifest.json) and [export provenance](data/provenance/Run_Provenance.json) |
| Table 3 | [Benchmark rankings](results/records/legacy/baseline_rankings.csv) |
| Table 4 | [Unrounded endpoints and percentage changes](results/records/temporal_example_endpoint_check.csv) |
| Section 3.1 | [Repeated labels](results/records/repeated_label_geometry_pairs.csv) and [excluded geometries](results/records/excluded_nonpolygon_records.csv) |
| Section 4.6 | [Area–volume residuals](results/records/area_volume_residuals.csv) |

## Citation and data access

The [citation file](CITATION.cff) lists the manuscript title and authors. When citing the analysis, include the code revision you used. For inventory access, contact the corresponding author, Anjali A. Jagtap. Access depends on the applicable source permissions.

The project metadata do not establish the upstream inventory version or a national boundary. The findings apply to the supplied project subset. No redistribution licence for the inventory is documented.
