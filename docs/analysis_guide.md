# How to read the GLVI results

## Which observations enter each calculation?

The 2008 benchmark uses 2,079 polygon records with 2,031 distinct source labels. The area–volume analysis pools 20,681 eligible polygon observations from 2008 through 2017. The two excluded records, one in 2009 and one in 2016, have nonpolygon geometry. The [annual counts](../results/annual_inventory_counts.csv) report distinct labels **before** those exclusions.

In 2008, 45 labels occurred more than once. Of the 52 polygon pairs sharing a label, 34 were disjoint and 18 touched at the boundary. All had zero intersection area. The baseline retains these polygons. Each [selection rule](../results/identifier_selection_sensitivity.csv) keeps one polygon per label, using export order, minimum area or maximum area. Each rule removes 48 records. Matching labels across years alone cannot establish that the polygons represent the same physical lake.

The project inventory covers a subset of High Mountain Asia. The 2008 records carry nine subregion labels. The source metadata do not identify the upstream inventory version, geographic selection rule or delineation procedure. National coverage and complete regional coverage remain unverified.

## How is the index calculated?

The Glacial Lake Vulnerability Index (GLVI) is the weighted sum of six components. The name follows the original implementation. The calculation measures relative screening priority and does not account for downstream exposure.

| Component | Source field | Transformation | Benchmark weight |
| --- | --- | --- | ---: |
| V · Reported volume | `volume_m3` | Min–max | 0.25 |
| A · Area | `area_m2` | Min–max | 0.20 |
| E · Elevation | `GL_Elev` | Inverse min–max | 0.15 |
| D · Glacier distance | `Distance` | Inverse min–max | 0.15 |
| P · Perimeter | `GL_Peri` | Min–max | 0.10 |
| T · Type | `GL_Type` | Scheme-specific score | 0.15 |

For each continuous variable, subtract the minimum and divide by the range. For E and D, subtract this scaled value from one. The same limits apply to both sides of a comparison. The exact upstream definitions and units of elevation, distance and perimeter remain unverified.

| Directory | Treatment of the type term |
| --- | --- |
| [legacy](../results/legacy/) | The original dam-type lookup gives every polygon the default 0.5 because the source categories describe glacier relationships. |
| [type_free](../results/type_free/) | Omit T and divide the remaining weights by 0.85. |
| [contact_proxy](../results/contact_proxy/) | Set T to 1 for proglacial, supraglacial and ice-marginal lakes, and 0 for unconnected lakes. This tests a binary glacier relationship. |

The [category counts](../results/type_mapping.csv) document the four observed labels. Each scheme has its own reference ranking. [Between-scheme comparisons](../results/type_scheme_comparison.csv) use the original benchmark as the reference.

Scores enter five descriptive bands with cutpoints 0.20, 0.40, 0.60 and 0.80. A value exactly on a cutpoint enters the higher band. Bands 1–5 correspond to Very Low, Low, Moderate, High and Very High. The benchmark equals 0.85 times the type-free score plus 0.075. The two rankings therefore agree, while applying the same cutpoints changes band membership.

## Where do the paper’s results come from?

| Paper location | Files and interpretation |
| --- | --- |
| Section 3.1 and Table 2 | [Inventory counts](../results/annual_inventory_counts.csv) and [benchmark classes](../results/legacy/class_distribution.csv). The percentage denominator is 2,079. |
| Tables 3 and 4 | The complete S1 contains the 2008 rankings and the unrounded temporal endpoints under `results/records/`. The examples select the largest polygon for each label in each endpoint year. Change equals 100 × (2017 value / 2008 value − 1). |
| Section 4.4 | [Spearman correlations](../results/spearman_correlations.csv) and [variance inflation factors](../results/predictor_vif.csv). The VIF calculation log-transforms the three positive size attributes and standardizes the predictors. The code reports infinity when 1 − R² is below 10⁻¹². |
| Table 5 | [Local and structural sensitivity](../results/local_and_structural_sensitivity.csv) includes the reference, equal weights, one-at-a-time changes of ±20%, and size-weight transfers. |
| Section 4.5 | [Joint weight summary](../results/joint_weight_summary.csv) and [selection checks](../results/identifier_selection_sensitivity.csv). The full experiments use 20,000 draws. Rows with 10,000 draws use the first half of the same sequence. |
| Section 4.6 | [Volume diagnostics](../results/volume_diagnostics.json) record the direct equation test and the separate fitted power law. |

### Interpreting the structural comparisons

The original weights give volume, area and perimeter a combined weight of 0.55. Both primary tests remove V and P.

- `original_remove_VP_renormalize` divides each remaining weight by their sum. The benchmark weight on area becomes 0.20 / 0.65, approximately 0.308.
- `one_size_term_fixed_size_budget` transfers both removed weights to area, keeping its benchmark weight at 0.55.

Spearman correlation uses average ranks for ties. Top lists sort by descending score and then ascending polygon identifier. For the top 20, each shared polygon contributes five percentage points of overlap. Class agreement measures the proportion of records in the same score band.

### Reading the joint experiments

Each of the three schemes uses two weight distributions. The bounded experiment multiplies each active reference weight by an independent uniform draw between 0.5 and 1.5 before renormalization. The Dirichlet experiment uses a parameter of one for each active component. Each run initializes the random generator with seed 42. The same seed can produce common draws across schemes, so the six runs should be interpreted separately.

Each scheme folder contains weights, metrics by draw, quantile summaries and a prefix comparison for both distributions. Row 1 of the weights corresponds to draw 1 of the metrics. The 5th and 95th percentiles describe variation across the specified weights. They do not estimate flood probabilities or physical confidence bounds.

### Checking the volume equation

Equation 6 evaluates `V = 0.104 × A^1.42` with area in m² and volume in m³, following Huggel et al. (2002) as cited in the manuscript. All 20,681 observations match at relative tolerance 10⁻¹⁰ and absolute tolerance 10⁻⁶ m³. The maximum absolute relative residual in the reference results is 5.9254 × 10⁻¹⁶.

Equation 7 presents a separate log-space fit in km² and million m³. Its displayed coefficient 34.438 and exponent 1.420 are rounded. Reproduce the residual check with Equation 6. A formula match shows numerical dependence. The original volume-generation script and independent bathymetry were unavailable.

## Figure files

The supplied graphics retain their manuscript numbering. The original Earth Engine map in Figure 2 appears only in the manuscript.

| Figure | Subject | Formats |
| --- | --- | --- |
| 1 | Benchmark screening classes in 2008 | [PDF](../figures/fig01_baseline_glvi_classes.pdf) · [PNG](../figures/fig01_baseline_glvi_classes.png) |
| 3 | Area and reported volume for the highest-ranked source label | [PDF](../figures/fig03_area_and_reported_volume.pdf) · [PNG](../figures/fig03_area_and_reported_volume.png) |
| 4 | Predictor rank correlations | [PDF](../figures/fig04_predictor_correlations.pdf) · [PNG](../figures/fig04_predictor_correlations.png) |
| 5 | Benchmark ranking under equal weights and one-at-a-time perturbations | [PDF](../figures/fig05_weight_sensitivity.pdf) · [PNG](../figures/fig05_weight_sensitivity.png) |

## Input provenance and reproducibility

The complete archive contains two exports from 22 October 2026 of assets with update dates of 13 June 2025. The export paths retain matching screening attributes but can differ in coordinate precision. The analysis uses the JSON snapshots to validate geometry and checks the screening attributes against the independent CSV export.

| Path in the complete S1 archive | Purpose |
| --- | --- |
| `data/table4_labels.csv` | Three source labels from Table 4, in manuscript order, used to select the examples. |
| `data/annual_feature_records.csv` | Independent annual export, including geometry text. |
| `data/source_record_attributes.csv` | Source attributes, geometry keys, row positions and categorical scores. |
| `data/snapshots/glacial_lakes_YYYY.json` | Ten annual feature collections, from 2008 to 2017. |
| `data/provenance/Run_Provenance.json` | Read-only export settings and the limits of the available source information. |
| `data/provenance/Source_Asset_Manifest.json` | Original export metadata and hashes. These refer to a separate export and cannot verify the bytes of the analysis snapshots. |
| `results/records/` | Record-level rankings, rank stability, residuals, geometry comparisons, excluded rows and `temporal_example_endpoint_check.csv`. |

Use [input checksums](input_checksums.json) to identify the 14 archived input files and the list of Table 4 labels. The runner checks these files before opening the inventory. Preserve their bytes, including the line endings of the original CSV. No credentials or live Earth Engine connection are needed.

[The archived environment](../results/analysis_environment.json) describes the original analysis. The [requirements](../requirements.txt) pin the four libraries needed for the offline calculations. The analysis script recomputes tables and diagnostics. The original PDF and PNG figures are supplied separately. Each run writes to `reproduced/basic/` or `reproduced/joint/` and compares its outputs with the available reference files. Numerical comparisons allow relative tolerance 10⁻¹⁰ and absolute tolerance 10⁻¹² for platform differences. The environment record is excluded from numerical comparison.
