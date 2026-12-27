# Potency Gains and Losses When Choosing a Chlorine Position from an Aromatic Fluorine Scan

If only one chloro analogue can be made, how useful is the most potent fluoro analogue for choosing its position? This repository reproduces the retrospective comparisons between positions, the gains and losses relative to the best starting compound, and the sensitivity to missing chlorine measurements.

**Start with the [19 reference tables](replay/results/)** to inspect the results. To recalculate them, use the commands below. The [analysis guide](replay/README.md) explains how to interpret each input, endpoint and output.

## Reproduce the results

Use 64-bit Python 3.12. With Git, start by cloning the repository. You can also [download the ZIP](https://github.com/BOYA1999/Potency-Gains-and-Losses/archive/refs/heads/main.zip), extract it, and open a terminal in the folder containing `replay/`. If you use the ZIP, go straight to the commands for your operating system.

```sh
git clone https://github.com/BOYA1999/Potency-Gains-and-Losses.git
cd Potency-Gains-and-Losses
```

**Windows PowerShell**

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r replay\requirements.txt
.\.venv\Scripts\python.exe -B replay\run.py
```

**macOS or Linux**

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r replay/requirements.txt
.venv/bin/python -B replay/run.py
```

The calculation runs offline after installation. It uses [14 input tables](replay/inputs/inputs_manifest.csv), including filtered activity records and previously computed model scores. No database server, GPU or model download is needed.

## Check the run

The script verifies the input checksums, writes new tables to `replay/recalculated/` and compares them with [replay/results/](replay/results/). It leaves the reference tables unchanged. A successful run ends with `Validated 19 result tables.` followed by the number of exact matches.

- Append `--exact` to the run command to require all 19 tables to match byte for byte. By default, the comparison allows small numerical differences across environments.
- Append `--out my_results` to write to another directory. A second run in the same output directory replaces its calculated tables.
- If a checksum fails, extract a fresh copy. Avoid opening and saving the input CSVs in a spreadsheet editor before running the analysis. Keep Python assertions enabled.

## Find a result

| Question | Reference table | Rows to inspect |
|---|---|---|
| Does the stronger fluoro position retain its lead after chlorination? | [Position ranking](replay/results/rank_sensitivity.csv) | `analysis = series` |
| Does the selected chloride gain or lose potency? | [Decision outcomes](replay/results/decision_summary.csv) | `benchmark = best_H_F`, `cut = 0.3` |
| How much can missing chloride measurements change the comparison? | [Outcome bounds](replay/results/bounds_summary.csv) | `cut = 0.3` |
| Do archived model scores improve the ranking across sources? | [Model comparisons](replay/results/score_summary.csv) | Compare each training source with its held-out test source. |

For example, the later human ChEMBL panel (`ChEMBL_later`) contains 182 series in the single-choice comparison. At a threshold of 0.30 log units, the selected position yielded 67 losses and 35 gains. A uniform choice among positions with both measurements gives 82 expected losses and 25 expected gains. These correspond to an 8.2 percentage point reduction in losses and a 5.5 percentage point increase in gains. The ranking analysis uses different eligibility criteria. For the corresponding human patent series, filter the same table on `panel = Patents_human`.

## Working with the CSV files

Keep the inputs, scripts and results from the same checkout together. The tables use descriptive labels for the patent panel (`Patents_human`), membership in the original paired positions (`in_paired_set`) and the analysis that retains the paired choice while updating its benchmark (`paired_choice_full_benchmark`). If you have an older extract, use the [identifier guide](replay/README.md#measurements-and-identifiers) before joining tables.

## Scope and attribution

This workflow starts from the supplied extracts. It does not refit the molecular language models, rebuild the full source databases or generate manuscript figures. The [analysis guide](replay/README.md#input-provenance) describes the upstream files and the separate optional extraction step.

The [MIT license](LICENSE) covers the repository code. ChEMBL and BindingDB records retain their [source attribution and license terms](replay/README.md#source-attribution).
