<h1 align="center">NanoRemix</h1>

<p align="center"><strong>RNA modification detection from Oxford Nanopore direct RNA sequencing</strong></p>

<div align="center">

[Framework](#1-model-framework) · [Coverage](#2-modification-coverage) · [Signal models](#3-signal-models) · [Quick start](#4-quick-start) · [Parameters](#43-parameter-selection) · [Binary and Multi](#5-binary-and-multi-class-prediction) · [Reads to sites](#6-from-reads-to-sites)

</div>

<a id="1-overview"></a>

## 1. Model framework

NanoRemix estimates which form of a nucleotide is present at **one position on one RNA read**. As the nucleotide moves through the pore, it contributes to several overlapping current measurements. The signal model combines these measurements with the surrounding sequence. An optional sequence model uses an 81 nt window centered on the same base.

![Figure 1. NanoRemix training and test data, signal and sequence classifiers, and read-level and site-level analysis.](docs/figures/figure-1.png)

**Figure 1.** The lower left panel follows one nucleotide through nine RNA004 windows. The two model branches in the middle produce class probabilities. On the right, NanoRemix can combine these probabilities for each read. [Site analysis](#6-from-reads-to-sites) then combines evidence across reads covering the same position. [View full size](docs/figures/figure-1.png)

## 2. Modification coverage

The RNA002 and RNA004 signal models cover **15 distinct modifications**. They share 11 modifications and both recognize unmodified A, C, G and U.

![RNA002 covers 14 modifications, including I, f5C and m7G. RNA004 covers 12, including Gm. The other 11 are shared.](docs/figures/modification-coverage.png)

For I, f5C, Ψ and m1Ψ in the figure, use `Inosine`, `FormylC`, `pseudoU` and `m1psi` on the command line. [All labels by base and chemistry](USER_GUIDE.md#model-coverage)

## 3. Signal models

<p align="center">
  <img src="docs/figures/figure-2a.png" width="660" alt="Figure 2a. RNA002 and RNA004 sensing windows and four measurements of the current signal.">
</p>

*Figure 2a. Each pore window contributes four signal features.*

**Input.** The pore on the left senses the 5-mer (RNA002) or 9-mer (RNA004) shown in the middle. As the strand advances, the target occupies a different position in each overlapping window. The four panels on the right show the mean, median and standard deviation of the current, plus the dwell length for each window. Five overlapping 5-mers give **9 nt of context and 20 values**. Nine overlapping 9-mers give **17 nt and 36 values**.

**Prediction.** S1 scores each window separately and combines the scores. S2 scores all windows and their flanking bases together. Both strategies support Binary and Multi. [How the features are encoded](docs/MODELS.md#binary-strategies-and-sf7)

**Output.** In `predictions.tsv`, an accepted row (`status=ok`) contains a probability for each competing label, the winning `predicted_label` and its `confidence`. For example, if `prob_m6A=0.90` and `prob_A=0.10` in a Binary run, the call is `m6A` with confidence `0.90` on that read.

On the synthetic RNA004 panel *ivet004 Construct*, the study reported 96.4% multi-class accuracy and a macro-F1 of 0.965 (Fig. 4e).

## 4. Quick start

### 4.1 Install and check the environment

Use Python 3.10 or 3.11. Run the Bash examples from the repository root and choose a fresh output path for each run.

```bash
git clone https://github.com/iris982022/nanoremix_tool_ENG_modified.git
cd nanoremix_tool_ENG_modified
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
nanoremix --version
nanoremix catalog --chemistry RNA004
```

The CLI should report `0.3.1`. This installation is enough for the [two-read example](#two-read-example).

<details>
<summary><strong>For signal inference, install the model dependencies and verify the weights</strong></summary>

Install the [v0.3.0 weights](USER_GUIDE.md#4-install-and-check-the-weights) for your chemistry and task. For both examples in Section 5, [verify and extract](USER_GUIDE.md#verify-downloads) the RNA004 Binary and Multi ZIPs into `models/`.

```bash
python -m pip install -e '.[models]' -c constraints-models.txt
for task in binary multi
do
  nanoremix doctor --chemistry RNA004 --task "$task" --mods all \
    --strategy s2 --data-type synthetic --strict \
    --model-root models --model-checksums models/SHA256.json || break
done
```

Check for `"preflight_passed": true` for each task. Here `synthetic` limits the check to signal models. Use `--trust-model-files` only with [verified weights](SECURITY.md). [Model setup and macOS OpenMP](docs/MODELS.md#install-and-verify)

</details>

### 4.2 Prepare model inputs

Start with the pipeline for your sequencing kit. If you already have a prepared table, check the [input columns](#prepared-table) below. The upstream tools use [separate environments](docs/guide_20261104/PREPROCESSING.md). Run `nanoremix prepare` in the environment from Section 4.1.

**RNA002 · FAST5 to Step4.** Basecall with Guppy, split the output into single-read FAST5 files, then use Tombo and GraphMap to align the signal to the matching transcriptome. Extract 5-mer events and keep the coordinate file alongside the Step4 TSV.

<details>
<summary><strong>RNA002 commands</strong> · Guppy, single-read FAST5, Tombo and Step4 extraction</summary>

Start with a fresh `run002/` directory. Replace the input paths, flow cell and Python executable for your setup. Ensure `guppy_basecaller`, `multi_to_single_fast5`, `tombo` and `graphmap` are on your `PATH`. The [reference pipeline](docs/guide_20261104/PREPROCESSING.md#1-rna002-fast5-to-step4) uses Guppy 6.3.8, ont-fast5-api 4.1.1, Tombo 1.0 and GraphMap 0.5.2.

```bash
(
  set -euo pipefail
  tools002=upstream_reference/RNA002/python
  py002=/path/to/feature-env/bin/python
  mkdir run002
  mkdir run002/guppy run002/single
  guppy_basecaller -i /path/to/fast5 -s run002/guppy \
    --flowcell FLO-MIN106 --kit SQK-RNA002 --recursive --fast5_out --device cuda:0
  multi_to_single_fast5 -i run002/guppy/workspace -s run002/single -t 8 --recursive
  cp /path/to/transcriptome.fa run002/reference.fa
  tombo resquiggle run002/single run002/reference.fa \
    --basecall-group Basecall_1D_000 --basecall-subgroups BaseCalled_template \
    --graphmap-executable "$(command -v graphmap)" --include-event-stdev \
    --failed-reads-filename run002/failed.tsv --processes 8 --align-processes 8
  "$py002" "$tools002/validate_tombo_fast5.py" --fast5-dir run002/single \
    --sample-size 2000 --min-ready 10 --min-ready-fraction 0.01
  find run002/single -name '*.fast5' -type f | LC_ALL=C sort > run002/fast5.list
  "$py002" "$tools002/extract_tombo_step4.py" --fast5-list run002/fast5.list \
    --output-prefix run002/sample.step4 --workers 8 --clip 10 --rna
)
```

</details>

```bash
nanoremix prepare --input run002/sample.step4.feature.tsv \
  --chemistry RNA002 --format step4 --output prepared002.csv
```

**RNA004 · POD5 to Step6.** We recommend Dorado with move tables (`--emit-moves`), alignment to the matching reference, and Remora for 9-mer signal extraction. Merge the features and coordinates into a Step6 CSV.

<details>
<summary><strong>RNA004 commands</strong> · Dorado, SAMtools, Remora and Step6 merge</summary>

Place the POD5 files for one split under `pod5/split0/`. The [reference pipeline](docs/guide_20261104/PREPROCESSING.md#3-rna004-pod5-to-step6) uses Dorado 1.3.0 and ont-remora 3.3.0. Set the paths below to your local files. The regions CSV has columns `seqnames,start,end,strand`. The zero-based interval `[start,end)` lists **9-mer start positions**. A center at position 100 needs starts 92 through 100, so use `[92,101)`.

```bash
(
  set -euo pipefail
  tools004=upstream_reference/RNA004
  py004=/path/to/remora-env/bin/python
  model=/path/to/rna004_130bps_hac@v5.2.0
  ref=/path/to/reference.fa
  regions=/path/to/regions.csv
  mkdir run004
  mkdir run004/aligned run004/features
  dorado basecaller --emit-moves --recursive "$model" pod5/split0 > run004/calls.bam
  dorado aligner "$ref" run004/calls.bam \
    | samtools view -bh -F 2308 -q 10 - \
    | samtools sort -o run004/aligned/split0_sorted.bam -
  samtools index run004/aligned/split0_sorted.bam
  "$py004" "$tools004/preprocess_pipeline/feature_extraction_rna004.py" \
    --pod5_dir pod5 --bam run004/aligned --reg "$regions" \
    --level "$tools004/assets/9mer_levels_v1.txt" --output run004/features \
    --threads 8 --run-id sample004 --splits 0 --kmer 9 --step 1 --resquiggle True
  "$py004" "$tools004/preprocess_human_pipeline/merge_step6.py" \
    --input-dir run004/features --output run004/step6.csv
)
```

</details>

The built-in Step6 converter requires **explicit `+` strands** and one reference per read. For negative or mixed strands, use a [strand-aware prepared table](docs/KNOWN_LIMITATIONS.md) that preserves the orientation of both sequence and signal.

```bash
nanoremix prepare --input run004/step6.csv \
  --chemistry RNA004 --format step6 --output prepared004.csv
```

<a id="prepared-table"></a>

**Prepared table.** Use a CSV or TSV with a header and one row per candidate per read. Keep the signal normalization used by the extractor. Both chemistries use the column name `9mer_final`. The four signal columns for window `i` are `mean_output{i}`, `median_output{i}`, `std_output{i}` and `length_output{i}`, starting at `i=1`.

| Example input | `9mer_final` | Window indices | Example columns for the last window |
| --- | --- | --- | --- |
| [RNA002 CSV](docs/guide_20261104/examples/RNA002_prepared_with81.csv) | 9 nt, center at base 5 | 1–5 | `mean_output5` … `length_output5` |
| [RNA004 CSV](docs/guide_20261104/examples/RNA004_prepared_with81.csv) | 17 nt, center at base 9 | 1–9 | `mean_output9` … `length_output9` |

For site analysis, keep `sample_id`, `read_id`, `reference_name`, `pos` and `strand` with each candidate. For RNA002, [join the coordinate file by `id`](docs/guide_20261104/PREPROCESSING.md#2-rna002-reference-coordinates-for-fusion). For positive-strand RNA004 Step6, use `ref_name` and the zero-based center `ref_start + 4`. Use a unique `record_key` when joining observations. [Full input format](docs/INPUTS.md#prepared-feature-input)

### 4.3 Parameter selection

**Choose the task and candidate labels.** Use `--task binary` to test a modification against its unmodified base. Use `--task multi` to compare several forms of the same base. Select labels with **one** of `--mods` and `--targets`.

| Selection | Example | Labels considered |
| --- | --- | --- |
| One Binary pair | `--task binary --mods m6A` | A and m6A |
| Several Binary pairs | `--task binary --mods m6A,m5C` | A vs m6A at A positions and C vs m5C at C positions |
| All three Binary pairs | `--task binary --mods all` | Adds U vs pseudoU to the two pairs above. G has no Binary pair. |
| Multi subset | `--task multi --mods m6A,m1A` | A, m6A and m1A with the default `--canonical matching` |
| Exact Multi list | `--task multi --targets A,m6A,m1A` | Exactly the listed labels. Include A explicitly to allow an unmodified call. |
| All Multi labels | `--task multi --mods all` | All supported labels for the center base. At RNA004 A, these are A, m6A, m1A and Am. |

With `--mods`, `--canonical matching` adds the corresponding unmodified bases. `--canonical all` includes all four unmodified bases. For `--targets`, each modification needs at least one competitor in the same base family. For example, `--targets m6A,m1A` forces a choice between those two modifications at A positions. Include `A` when an unmodified base is possible.

**Choose the input and evidence.** The signal and sequence branches can run separately or together.

| Parameter | Choices | How to choose |
| --- | :---: | --- |
| `--chemistry` | 3 | `RNA002` or `RNA004` selects the kit. `auto` (default) uses the chemistry column or context length. |
| `--input-kind` | 2 | `features` (default) runs the signal model with weights. `probabilities` reads [precomputed scores](docs/INPUTS.md#precomputed-third-generation-probabilities). |
| `--mode` | 4 | `thirdgen` uses signal, `secondgen` uses sequence, `fused` combines them, and `both` writes signal and fused results separately. |
| `--strategy` | 3 | `s1` combines individual window scores. `s2` (default) scores windows jointly. `both` writes separate S1 and S2 tables. |

For Multi with precomputed scores, keep the [full probability vector](docs/INPUTS.md#precomputed-third-generation-probabilities) even when you select a subset. For sequence evidence, supply an aligned 81 nt window with the sequence model or [all 15 sequence probabilities](docs/INPUTS.md#second-generation-input). As a shortcut, replace `--mode` with `--data-type synthetic` for signal only or `--data-type biological` for fusion. [Examples for each mode](USER_GUIDE.md#compare-modes)

**Filter the calls.** Confidence depends on the candidates you keep. In the [RNA004 probability example](docs/guide_20261104/examples/RNA004_both_probabilities.csv), excluding Am raises the S2 confidence for m6A on `read-0` from 0.689 to 0.697 because NanoRemix rescales the remaining probabilities.

| Parameter | Default | Effect |
| --- | --- | --- |
| `--min-confidence` | `0` | Set a minimum probability for the winning label, including unmodified calls. |
| `--min-selected-mass` | `0` | Set the minimum fraction of the original family probability that a subset must retain before rescaling. |
| `--output-filter` | `all` | `all` exports every row, `retained` keeps accepted calls, and `modified` keeps only accepted modifications. The audit always includes every row. |

Both thresholds range from 0 to 1. [All parameters and defaults](docs/OPTIONS.md#predict-and-validate)

<a id="7-run-the-trained-models"></a>

## 5. Binary and multi-class prediction

[Install and verify the weights](#41-install-and-check-the-environment) first. Both commands run S2 on the same [four artificial RNA004 observations](docs/guide_20261104/examples/RNA004_prepared_with81.csv). For your own data, replace `--input` with `prepared004.csv` or use `prepared002.csv` with `--chemistry RNA002` and the corresponding weights.

<a id="5-binary-classification"></a>

### 5.1 Binary

```bash
nanoremix predict --input docs/guide_20261104/examples/RNA004_prepared_with81.csv \
  --chemistry RNA004 --task binary --mods all --mode thirdgen --strategy s2 \
  --model-root models --model-checksums models/SHA256.json --trust-model-files \
  --output results/binary
cat results/binary/thirdgen/s2/predictions.tsv
```

<a id="6-multi-class-analysis"></a>

### 5.2 Multi-class

```bash
nanoremix predict --input docs/guide_20261104/examples/RNA004_prepared_with81.csv \
  --chemistry RNA004 --task multi --mods all --mode thirdgen --strategy s2 \
  --model-root models --model-checksums models/SHA256.json --trust-model-files \
  --output results/multi
cat results/multi/thirdgen/s2/predictions.tsv
```

**Example.** At the C position on `read-1`, Binary compares C with m5C and calls `m5C` (0.704). Multi also considers hm5C and ac4C and calls `ac4C` (0.695). Each confidence is conditional on the labels in that comparison.

<a id="7-from-reads-to-sites"></a>
<a id="8-from-reads-to-sites"></a>

## 6. From reads to sites

<a id="two-read-example"></a>

**Two reads at one site.** The [example CSV](examples/minimal_binary_probabilities.csv) supplies S2 probabilities for two reads at `site-001`. This example runs without model weights.

```bash
nanoremix predict --input examples/minimal_binary_probabilities.csv \
  --chemistry RNA004 --task binary --mods m6A \
  --input-kind probabilities --mode thirdgen --strategy s2 \
  --output results/quickstart
```

**Calculate the fraction called m6A.** Count each accepted read once per site, including reads called unmodified A. Use `selection_audit.tsv` to keep the denominator available even when `--output-filter modified` is set. In this example, `site_id` identifies a single position in one sample and strand.

```bash
python - <<'PY'
import pandas as pd

audit = pd.read_csv("results/quickstart/thirdgen/s2/selection_audit.tsv", sep="\t")
keys = ["site_id"]
reads = audit.loc[audit["center_ref_base"].eq("A")].copy()
ids = keys + ["read_id"]
if reads[ids].isna().any().any() or reads.duplicated(ids).any():
    raise ValueError("Check site and read identifiers before counting")
reads["accepted"] = reads["status"].eq("ok")
reads["m6A"] = reads["accepted"] & reads["predicted_label"].eq("m6A")
sites = reads.groupby(keys)[["accepted", "m6A"]].sum()
sites["fraction_m6A"] = sites["m6A"].div(sites["accepted"].where(sites["accepted"] > 0))
sites.to_csv("results/quickstart/sites.tsv", sep="\t", na_rep="NA")
print(sites)
PY
```

```text
          accepted  m6A  fraction_m6A
site_id
site-001         2    1           0.5
```

One read favors m6A and one favors A, so the fraction is **1/2 = 0.50**. A site with zero accepted reads gets `NA`.

For your own Binary or Multi run, use its audit file and change the output path. Set `keys = ["sample_id", "reference_name", "pos", "strand"]` after [adding those columns](#prepared-table). Keep all accepted competitors for the base in the denominator. Choose minimum coverage and support thresholds using matched controls.

<details>
<summary><strong>Compute the S1 × S2 site score in Figure 1</strong></summary>

The figure uses the probabilities for each label. At each site, take the mean across the same accepted reads for each strategy, then the geometric mean across S1 and S2 for each label. Normalize these values across the competing labels. This example uses the A family in the [RNA004 Multi probability table](docs/guide_20261104/examples/RNA004_both_probabilities.csv).

```bash
nanoremix predict --input docs/guide_20261104/examples/RNA004_both_probabilities.csv \
  --chemistry RNA004 --task multi --mods all --mode thirdgen \
  --input-kind probabilities --strategy both --output results/site-score

python - <<'PY'
import pandas as pd

keys = ["sample_id", "reference_name", "site_id", "strand"]
cols = ["prob_A", "prob_m6A", "prob_m1A", "prob_Am"]

def read_calls(strategy):
    path = f"results/site-score/thirdgen/{strategy}/predictions.tsv"
    table = pd.read_csv(path, sep="\t")
    calls = table.loc[table["center_ref_base"].eq("A") & table["status"].eq("ok")]
    return calls.set_index("record_key", verify_integrity=True)

s1, s2 = read_calls("s1").align(read_calls("s2"), join="inner", axis=0)
ids = keys + ["read_id"]
if not s1[ids].equals(s2[ids]) or s1[ids].isna().any().any() or s1.duplicated(ids).any():
    raise ValueError("Check matched read and site identifiers")
mean1 = s1.groupby(keys)[cols].mean()
mean2 = s2.groupby(keys)[cols].mean()
scores = (mean1 * mean2).pow(0.5)
total = scores.sum(axis=1)
scores = scores.div(total.where(total > 0), axis=0)
scores["matched_reads"] = s1.groupby(keys).size()
scores.to_csv("results/site-score/sites.tsv", sep="\t", na_rep="NA")
print(scores.round(3).to_string())
PY
```

For `site-0` the two strategies share one accepted read and the m6A score is **0.689**. Sites without matched reads are absent from the output. A zero normalization sum gives `NA`. To use your own Multi predictions, run Section 5.2 with `--strategy both` and a new output directory. Update the path, site keys, center base and probability columns to match the selected family.

</details>

---

[Site filtering and the S1 × S2 score in Figure 1](USER_GUIDE.md#site-level-analysis) · [User guide](USER_GUIDE.md) · [Pretrained models](https://github.com/iris982022/nanoremix_tool_ENG/releases/tag/v0.3.0) · [CLI reference](docs/OPTIONS.md) · [Limitations](docs/KNOWN_LIMITATIONS.md) · [License](LICENSE)
