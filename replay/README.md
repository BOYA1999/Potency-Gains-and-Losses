# Fluorine scan analysis guide

This directory contains the filtered measurements, frozen model contrasts and scripts for the retrospective analyses. See the [repository homepage](../README.md) for Windows, macOS and Linux setup instructions.

## Quick start

Open a terminal in the `replay/` directory with your Python 3.12 environment active. Install the dependencies once. The calculation then runs offline on a CPU.

```sh
python -m pip install -r requirements.txt
python -B run.py
```

The reference environment used Python 3.12.0 on Windows x86-64, NumPy 1.26.4, pandas 2.3.3, RDKit 2026.03.3 and SciPy 1.17.1.

The script checks the 14 input checksums, recalculates all 19 CSV tables into `recalculated/` and compares them with the copies in `results/`. The latter stay untouched. Repeated runs replace the recalculated CSVs. Use `--out DIR` for a separate destination. Keep Python assertions enabled. Use `python -B run.py --exact` to require byte identity. The default accepts numeric differences within a relative tolerance of 1e-7 and absolute tolerance of 1e-8, with identical row and field order. Floating-point libraries and toolkit versions can affect exact comparisons. Prefer the pinned versions. SHA256SUMS.txt covers the files as distributed, excluding the checksum list itself.

## Measurements and identifiers

The series key combines `panel`, `doc` and `block`. Preserve document and block identifiers as strings. A series fixes the assay, target, endpoint and hydrogen-capped isomeric parent. An asterisk in the context marks the position of substitution. H, F and Cl denote log potencies at the parent and the two analogues. The atom code C denotes terminal methyl at an aromatic carbon. Potency is expressed as 9 minus the base-10 logarithm of the measured concentration in nM. A higher value indicates greater potency.

Each human set_id belongs to one data source. Match ChEMBL IDs to chembl_sets.csv and human patent IDs to patent_sets.csv. Numeric document, assay and activity keys are retained where available. Some ChEMBL fields use public CHEMBL accessions. The patent reaction set identifiers and entry DOIs are carried in the registry or measurement extract. The patent sequence field stores a grouping digest. The files contain no protein sequence strings or pretrained checkpoints.

| Panel | Records |
|---|---|
| `ChEMBL_early` | Human ChEMBL through 2020 |
| `ChEMBL_later` | Later human ChEMBL |
| `Patents_human` | Human patent assays from BindingDB |
| `Rodent_B` | Mouse and rat binding assays |
| `Mammal_B` | Other mammalian binding assays |

Missing values are blank. The same structure can appear in more than one assay. When comparing a separately archived copy with this checkout, match the patent cohort using `panel` or the corresponding `train` and `test` values. Do not join tables by row number alone.

- `expanded_sites.csv` uses `in_paired_set` for membership in the original set of positions with both F and Cl measurements.
- In `expanded_summary.csv`, `question = paired_choice_full_benchmark` keeps the original choice and uniform comparator but updates the benchmark using all measured F positions. The `same_unique_leader` row restricts the analysis to series where the same fluoro position remains the unique leader.

## Input provenance

See the [input manifest](inputs/inputs_manifest.csv) for filenames, row counts, SHA-256 digests and sources. The `origin` column records the source collection and file. The extra registries are needed only for the [optional extraction](#optional-input-extraction).

| Inputs in inputs/ | Contents and selection |
|---|---|
| reference.csv, rodent.csv, mammal.csv | Complete F/Cl position series from the original comparison. The rodent extract omits duplicate block 84. Some mammalian series lack a usable H measurement and contribute to ordering alone. |
| chembl_sets.csv, hydrogen.csv, patent_sets.csv | Site-level F/Cl and methyl measurements, known H matches and trace identifiers. The later ChEMBL extract additionally includes F/Cl pairs without an eligible H. |
| historical.csv, wide_targets.csv | One target and scaffold per historical matched set, and the distinct historical target identifiers from the larger site registry including singletons. |
| chembl_assays.csv, patent_assays.csv | Set-to-assay links. For patents the join also requires organism, accession and the sequence grouping digest. |
| chembl_registry.csv, patent_registry.csv | Additional observed halogen records for the study assays. The ChEMBL extract retains assay-level log potencies. The patent extract retains eligible normalized measurements and their edit lists. In the replay script, patent replicates spanning more than 0.30 log units are removed and the remaining log values are summarized by the median. |
| source_screen.csv | ChEMBL source labels and registry-level activity counts for Table S19. Each activity ID list is counted once within the document, assay, target and endpoint. |
| score_contrasts.csv | Six frozen Cl-minus-F contrasts derived from two query forms for MoLFormer, ChemBERTa and ChemLactica. The archive uses their recorded outputs. |

## Reading the outputs

All rate differences are in fractions. Multiply by 100 for percentage points. The suffixes _lo and _hi denote percentile limits. Each paired comparison uses the same 5,000 document-level bootstrap draws for the variables in that comparison, with a generator reset to seed 636910 and document identifiers sorted as strings. Series receive equal weight. In the target-weighted sensitivity, means are taken within target and target labels are resampled instead. Patent labels follow the recorded target names.

| Outputs in results/ | Reproduction and interpretation |
|---|---|
| decision_by_series.csv, decision_summary.csv | check.py reselects the unique strongest F at complete positions. In a series with a measured parent, the reference is the better of H and this F, or H alone for sensitivity. Risk reduction is the exact uniform loss probability minus the selected loss indicator. Success increase uses the reverse subtraction for gains. The continuous advantage is the sum of avoided shortfall and added surplus. The selected F, margin and uniform fields preserve the 12-significant-digit format of the source decision table. |
| expanded_sites.csv, expanded_by_series.csv, expanded_summary.csv | expand.py restores additional measured positions for the same later human and patent series. The original overlap screens are not reapplied at these extra positions. See the [field definitions](#measurements-and-identifiers) for the two comparisons. Flow counts before the `series` field describe the full original panel in both rows. |
| bounds_by_series.csv, bounds_summary.csv | The full menu consists of every measured F position in each retained series, whether Cl was measured there or not. The weight for a gain at a position is its selection indicator minus 1/k for k positions. The weight for protection against loss is its negative. Each missing event contributes the smaller or larger of zero and the weight to the respective endpoint. The two events are bounded separately. These are fixed-sample limits. The attached bootstrap intervals concern single endpoints. Observed event counts exclude missing selected outcomes. |
| rank_by_series.csv, rank_sensitivity.csv, wide_target_filter.csv | check.py compares positions separated by at least 0.30 log units in F, awards tied chlorides half a point and averages within series. It calculates the local topology comparator from the number of adjacent substituted ring atoms. Historical novelty is relative to the 28,901 matched sets or the early complete series as specified. verify.py repeats exclusion against the larger list of historical target IDs. These are overlapping subsets. |
| strict_joint.csv, strict_joint_checked.csv | The intersection of ranking, one-choice eligibility and absence of the target and Murcko scaffold in historical matched sets. The checked version also gives the gain of the original selection after expanding the starting benchmark. Here gain is a continuous log difference. In decision_by_series.csv it is an event indicator. |
| no_H_sites.csv, no_H_summary.csv | Later ChEMBL series lacking an eligible H. Source documents, capped parents, F/Cl members and templates are compared to the early and later human ChEMBL positional series. Graph comparison omits stereochemistry and isotope labels. The no-H groups support ordering only. |
| methyl_pairs.csv, methyl_summary.csv | At the same positions compare the F order with Cl and Me. A second question uses positions where both F and Me contrasts meet 0.30, then compares their predictions of the Cl order. |
| score_predictions.csv, score_summary.csv | extra_score.py estimates a no-intercept logistic regression with the observed F gap and compares it to one that adds the average signed vote of six archived margins. Each source serves as training data for the other. Each series has unit total weight. Predictors are scaled by training-set weighted root mean squares. The objective adds 0.005 times the squared coefficient norm to weighted mean log loss. A Cl tie gives a target of 0.5. Brier improvement is the baseline squared error minus the augmented error. Test document resampling conditions on the fitted coefficients. |
| S19_source_sensitivity.csv | source_checks.py reproduces Table S19 and the accompanying comparisons. The rows give all later ChEMBL records, omission of document 134615 (CHEMBL5728501, US-11026937-B2), publications alone and the registry resolution check. The rank, choice, bounds, noH, new, methyl and both_scans prefixes identify the main comparisons and subsets described above. |

The PUBLICATION restriction uses ChEMBL document types from baseline/results/cross_target_sources.csv. The resolution check retains groups with at least ten distinct log potencies and a modal fraction below 20% among distinct activity records in the filtered aromatic edit registry. Grouping is by document, assay, target and endpoint. These are alternative restrictions on later human ChEMBL. They leave the separate BindingDB sample unchanged. The records from the PAD4 patent were coded in ranges in the source table. Their archived numerical values are retained only to reproduce the database-scale comparisons. Exact within-bin differences cannot be recovered. The registry-based resolution check does not establish that all retained source values are exact.

## Validation and boundaries

The compact workflow independently rebuilds position choices and the topology comparison from the measurements. All 19 regenerated CSV files matched the reference tables byte for byte in the tested environment. verify.py checks 467 later ChEMBL scaffold assignments, key selection and ranking counts, and the lower and upper endpoints at 0.30 log units by enumerating every missing-event assignment within each of 284 series. The recorded files retain blank cells for unavailable outcomes. Bounds describe the retained menus only. Neither an unreported F position nor an unpublished series can be recovered by this procedure.

The analyses start after database filtering, structure normalization, archival scoring and site enumeration. Running `run.py` requires only this directory and the listed dependencies.

## Optional input extraction

Use [prepare_inputs.py](prepare_inputs.py) only to rebuild the compact inputs from separately obtained upstream data. Install `pyarrow==17.0.0` in addition to the replay dependencies. The following four resources are required.

- `--data` points to the extracted supporting-data subdirectory containing `03_data_interaction/`, the model score folder and `source/`. The script locates the positional reference table, score contrasts and nested site archive by their file patterns. Each must have exactly one match.
- `--registry` specifies the filtered ChEMBL site registry in Parquet format.
- `--patents` specifies the filtered BindingDB patent registry in Parquet format.
- `--normalization` specifies the tab-separated normalization map for patent structures.

The three registry and mapping files are outside this repository. The extractor recognizes historical patent-panel labels and writes the current `Patents_human` value. From `replay/`, replace the example paths with the actual locations and use a new output directory.

```bash
python -B prepare_inputs.py --data DATA_TREE --registry registry.parquet --patents patents.parquet --normalization normalization.tsv --out NEW_EXTRACTS
```

Reconstruction from original source releases additionally requires the upstream data and curation workflow. The replay does not query external services, regenerate model scores, reproduce the original database releases or generate manuscript art. No new experimental measurements were made.

## Source attribution

ChEMBL release 37, EMBL-EBI, [database DOI](https://doi.org/10.6019/CHEMBL.database.37). ChEMBL-derived data are adapted under [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). BindingDB-curated records originate from the October 2026 archive, [database article](https://doi.org/10.1093/nar/gkae1075), under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The public patent and reaction identifiers and ChEMBL activity identifiers support tracing individual records. Adaptations include filtering, structure matching and normalization, aggregation of replicate activities, conversion to log potency, calculation of orderings and statistical summaries. Source-specific terms apply. The code is project analysis code. No third-party software distributions, pretrained weights or original full database releases are included.
