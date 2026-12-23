# Glacial-lake screening in a High Mountain Asia project subset

**Supplementary Material S1**  ·  NEPT manuscript B-4468  ·  2008–2017

*Predictor Redundancy and Structural Sensitivity in a Heuristic Glacial-Lake Susceptibility Index for a High Mountain Asia Project Subset*

Sonali P. Kadam, Anjali A. Jagtap, Kanchan Warke, Ashwini Sengar, Kavita S. Sawant and Anjali P. Kadam

This repository contains the analysis code, summary tables, weight draws, metrics for each draw and four figures. It omits the source inventory, detailed polygon results and editorial records. **You can verify the summary tables without the inventory.**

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

## Recompute from the original inventory

A full rerun requires the `data` folder from the complete S1 archive. If you have an authorized copy, keep it outside this repository. The commands below assume the two extracted folders are next to each other.

```bash
python -m pip install -r requirements.txt
python run_analysis.py --data-dir ../NEPT_B4468_Supplementary_Material_S1/data --joint
```

Omit `--joint` for the baseline, geometry checks and local sensitivity analysis. The [runner](run_analysis.py) verifies the 14 archived inputs and the Table 4 label list, calls the [GLVI calculations](glvi_model.py) and compares new results with the archived tables. Keep the generated `reproduced/` folder private because it contains record-level outputs.

## Citation and data access

The [citation file](CITATION.cff) lists the manuscript title and authors. When citing the analysis, include the code revision you used. For inventory access, contact the corresponding author, Anjali A. Jagtap. Access depends on the applicable source permissions.

The project metadata do not establish the upstream inventory version or a national boundary. The findings apply to the supplied project subset. No redistribution licence for the inventory is documented.
