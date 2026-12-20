# NanoRemix User Guide

This English edition uses NanoRemix v0.3.1 and the original published v0.3.0 weights. For a first run, [install the CLI and try the probability examples](README.md#4-quick-start). The workflow below starts with FAST5 or POD5. If you already have a prepared feature table or compatible probabilities, start at [Prepare the input table](#3-prepare-the-input-table).

1. [Choose a model and evidence route](#1-choose-a-model-and-evidence-route)
2. [Preprocess raw reads](#preprocess-raw-reads)
3. [Prepare the input table](#3-prepare-the-input-table)
4. [Install and check the weights](#4-install-and-check-the-weights)
5. [Run predictions](#run-predictions) · [Compare modes](#compare-modes) · [RNA002 worked example](#55-run-an-rna002-example-from-step4)
6. [Interpret the output](#interpret-the-output) · [Site filtering and aggregation](#site-level-analysis)
7. [CLI parameters and fusion calculations](#7-cli-parameters-and-fusion-calculations)

<a id="model-coverage"></a>

## 1. Choose a model and evidence route

Choose RNA002 or RNA004 according to the sequencing kit used for the sample. Binary compares the three dedicated pairs A/m6A, C/m5C and U/pseudoU. You can request several pairs in one run. Multi compares the selected labels within each candidate's reference-base family.

| Reference base | RNA002 Multi modifications | RNA004 Multi modifications |
| --- | --- | --- |
| A | m6A, m1A, Inosine, Am | m6A, m1A, Am |
| C | m5C, hm5C, ac4C, FormylC | m5C, hm5C, ac4C |
| G | m7G, o8G | o8G, Gm |
| U | pseudoU, m1psi, m5U, Um | pseudoU, m1psi, m5U, Um |

The four unmodified classes are A, C, G and U. `--mods all` selects all modifications supported by the current route with their matching unmodified controls. Multi also accepts exact label lists such as `--targets A,m6A,m1A`. Run `nanoremix catalog --chemistry RNA004` to check class names.

| Route | Select with | Inputs |
| --- | --- | --- |
| Signal only (third generation) | `--mode thirdgen` | Prepared RNA002/RNA004 features and matching weights, or compatible precomputed third-generation probabilities |
| Signal and sequence fusion | `--data-type biological` | The signal-branch input plus a same-center 81 nt sequence and the shared SecondGen weights, or complete second-generation probabilities |
| Sequence only (second generation) | `--mode secondgen` | Candidate reference-base identity plus an 81 nt sequence and the shared model, or complete second-generation probabilities |

“Second generation” and “third generation” identify NanoRemix model branches. The sequence branch can use reference or event sequence aligned to the same RNA candidate. Using `--data-type biological --also-thirdgen --also-secondgen` writes fusion and both component outputs. S2 is the default third-generation strategy. Use `--strategy both` to write S1 and S2 separately.

<a id="preprocess-raw-reads"></a>

## 2. Preprocess raw reads

Run the sequencing tools in their own environments. Keep the reference version, strand, candidate coordinates and read IDs available for joining the generated features. The versions below describe the documented upstream workflows.

### 2.1 RNA002 FAST5 to Step4

1. Basecall with Guppy 6.3.8 and the RNA002 HAC configuration `rna_r9.4.1_70bps_hac.cfg`. Use `--fast5_out` to retain basecalled FAST5.
2. Use `multi_to_single_fast5` from ont-fast5-api 4.1.1 to split the FAST5 files.
3. Resquiggle against a matching cDNA reference using Tombo 1.0 with GraphMap 0.5.2. Verify corrected Events and Alignment and inspect failed-read counts.
4. Use `extract_tombo_step4.py` with `--rna --clip 10` to export the 5-mer feature table and synchronous coordinate sidecar. The extractor's Python environment used Python 3.6.9, NumPy 1.19.2 and h5py 2.10.0.
5. Run `prepare`. Every valid window of five consecutive, overlapping 5-mers produces a 9 nt context and retains the middle row's 20 signal values.

```bash
nanoremix prepare --input sample002.step4.feature.tsv \
  --chemistry RNA002 --format step4 --output prepared002.csv
```

Step4 TSV begins with `id, base, sequence_input, mean, std, median, length` in that order, followed optionally by `kmer_raw`. Each statistic has five pipe-separated values. The alternative `--format extracted` expects `id`, `sequence_input`, `fast5_prefix`, `fast5_order` and the 20 expanded `*_outputN` fields. For fusion, join the retained candidate `id` to the coordinate sidecar before extracting a same-center 81 nt window. The sidecar's reference coordinate identifies the window within the corresponding FASTA record. [Step4 example](docs/guide_20261104/examples/RNA002_step4.tsv) · [Extractor source](upstream_reference/RNA002/python/extract_tombo_step4.py)

<a id="rna004-pod5-to-step6"></a>

### 2.2 RNA004 POD5 to Step6

1. Basecall with Dorado 1.3.0 and `rna004_130bps_hac@v5.2.0` using `--emit-moves` to keep the move table.
2. Align to the matching reference, filter for primary mapped reads, and sort and index the BAM. The documented filter uses `samtools view -F 2308 -q 10`.
3. Extract 9-mer signal features using the bundled extractor, ont-remora 3.3.0 and `9mer_levels_v1.txt`. The template uses `--kmer 9 --step 1 --resquiggle True`. Candidate regions provide `seqnames,start,end,strand`, with zero-based, half-open intervals over 9-mer **start positions**.
4. Check NPZ and coordinate-sidecar row alignment, then merge them into the Step6 CSV. The feature table includes `read_id`, `ref_start`, `sequence_input`, `strand` and 36 statistics. Preserve `ref_name` and `ref_end` for provenance. For a Step6 9-mer, the reference center is `ref_start + 4`.
5. Convert explicit positive-strand Step6 rows. Nine consecutive, overlapping 9-mers produce a 17 nt context and retain the middle row's 36 signal values.

```bash
nanoremix prepare --input sample004.positive.step6.csv \
  --chemistry RNA004 --format step6 --output prepared004.csv
```

The legacy Step6 converter rejects negative or mixed strands, missing or invalid strand values, and reads assigned to multiple references in the same table. To score negative-strand candidates, use a validated adapter to construct an RNA-oriented prepared table with aligned sequence and signal slots. For fusion across splice junctions, obtain the contiguous 81 nt context from the matching transcript or verified CIGAR path. The bundled historical catalog adapters use known truth/catalog fields. [Step6 example](docs/guide_20261104/examples/RNA004_step6_positive.csv) · [Extractor source](upstream_reference/RNA004/preprocess_pipeline/feature_extraction_rna004.py)

The upstream command templates show full calls, intermediate filenames and coordinate joins. [RNA002 and RNA004 command templates](docs/guide_20261104/PREPROCESSING.md)

## 3. Prepare the input table

Use UTF-8 CSV or TSV with a header. Gzip is supported for prediction tables. Each row is one observation of a candidate center on a particular read. Keep a stable, globally unique `record_key` where possible. Retain `sample_id`, `read_id`, `site_id`, `reference_name`, `pos` and `strand` as needed.

### 3.1 Prepared signal features

| Field | RNA002 | RNA004 |
| --- | --- | --- |
| `9mer_final` | 9 nt, center position 5 | 17 nt, center position 9 |
| `mean_output1` through `mean_outputK` | K=5 | K=9 |
| `median_output1` through `median_outputK` | K=5 | K=9 |
| `std_output1` through `std_outputK` | K=5 | K=9 |
| `length_output1` through `length_outputK` | K=5 | K=9 |

The signal values follow the released models' feature and normalization definitions. Values must be finite, with nonnegative standard deviations and lengths. If present, `center_ref_base` must agree with the central base in `9mer_final`. [RNA002 feature example](docs/guide_20261104/examples/RNA002_prepared_with81.csv) · [RNA004 feature example](docs/guide_20261104/examples/RNA004_prepared_with81.csv)

### 3.2 Precomputed probabilities and sequence input

- With `--input-kind probabilities`, Binary needs one probability field per requested strategy and pair, such as `s2_prob_m6A`. Multi needs the complete chemistry-native axis for each requested strategy, 18 classes for RNA002 or 16 for RNA004. Probabilities are finite in [0,1]. Multi rows sum to 1 within an absolute tolerance of `1e-6`.
- For on-the-fly sequence inference, use `--sequence-column sequence81` or a FASTA with explicit identifiers and coordinates. The sequence must have 40 nucleotides on each side, a matching central base and a central 9/17 nt region consistent with the prepared context.
- For precomputed sequence evidence, supply all 15 `second_prob_<label>` columns inline or use `--second-probabilities second.tsv --join-on record_key`. The independent table needs unique, nonempty identity keys. Use the same candidate definition and reference orientation for both sources. [Exact column names and FASTA rules](docs/INPUTS.md)

## 4. Install and check the weights

Use Python 3.10 or 3.11. Install only the dependencies your input route needs.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[models]' -c constraints-models.txt
```

Use `'.[models,second]'` when you also compute sequence probabilities from 81 nt inputs. To run from precomputed probabilities alone, use `python -m pip install -e .`. On Windows PowerShell, activate the environment with `.\.venv\Scripts\Activate.ps1`.

| Task | RNA002 ZIP | RNA004 ZIP |
| --- | --- | --- |
| Binary | [RNA002 Binary](https://github.com/iris982022/nanoremix_tool_ENG/releases/download/v0.3.0/NanoRemix_v0.3.0_models_RNA002_Binary_20261104.zip) | [RNA004 Binary](https://github.com/iris982022/nanoremix_tool_ENG/releases/download/v0.3.0/NanoRemix_v0.3.0_models_RNA004_Binary_20261104.zip) |
| Multi | [RNA002 Multi](https://github.com/iris982022/nanoremix_tool_ENG/releases/download/v0.3.0/NanoRemix_v0.3.0_models_RNA002_Multi_20261104.zip) | [RNA004 Multi](https://github.com/iris982022/nanoremix_tool_ENG/releases/download/v0.3.0/NanoRemix_v0.3.0_models_RNA004_Multi_20261104.zip) |
| Sequence inference | [Shared SecondGen](https://github.com/iris982022/nanoremix_tool_ENG/releases/download/v0.3.0/NanoRemix_v0.3.0_models_SecondGen_20261104.zip) | Same shared ZIP |

<a id="verify-downloads"></a>

### 4.1 Verify the downloads and extract the weights

For the [two RNA004 feature runs](README.md#7-run-the-trained-models), download the two RNA004 ZIPs above and the [release checksum list](https://github.com/iris982022/nanoremix_tool_ENG/releases/download/v0.3.0/NanoRemix_v0.3.0_release_assets_SHA256SUMS_20261104.txt). Save them in `data/downloads/` under the repository root. Start from a clean model directory. On macOS or Linux, run the following block from the repository root. For a single task, keep only its filename in the loop.

```bash
(
  set -eu
  sums=data/downloads/NanoRemix_v0.3.0_release_assets_SHA256SUMS_20261104.txt
  for archive in NanoRemix_v0.3.0_models_RNA004_Binary_20261104.zip \
                 NanoRemix_v0.3.0_models_RNA004_Multi_20261104.zip
  do
    expected=$(awk -v name="$archive" '$2 == name {print $1}' "$sums")
    actual=$(shasum -a 256 "data/downloads/$archive" | awk '{print $1}')
    if [ -z "$expected" ] || [ "$actual" != "$expected" ]; then
      echo "Checksum failed for $archive" >&2
      exit 1
    fi
    unzip -n "data/downloads/$archive"
  done
)
```

The archives share `models/SHA256.json`. The `-n` option preserves the first copy. For other tasks, use the corresponding release filenames and checksum entries. If downloads fail verification, stop and check the source and file contents. Only load [trusted model files](SECURITY.md). Hashes establish agreement with the supplied index. Pickle files and model source code can execute code.

### 4.2 Check the selected model

Check the RNA004 Binary S2 assets used in the [feature examples](#53-rna004-feature-examples).

```bash
nanoremix doctor --model-root models --model-checksums models/SHA256.json \
  --chemistry RNA004 --task binary --mods m6A --strategy s2 \
  --data-type synthetic --strict
```

For `doctor`, `synthetic` scopes the inventory to third-generation assets. To check fusion with precomputed second-generation probabilities, choose `--data-type biological --second-source probabilities`. For a biological prediction using the signal branch alone, set `--mode thirdgen` on `predict`. [Model layout and compatibility](docs/MODELS.md)

<a id="run-predictions"></a>

## 5. Run predictions

The feature format depends on chemistry. The weight ZIP depends on **both** chemistry and task. Use the combinations in this table to select files and arguments.

| Configuration | Prepared input | `--chemistry` | `--task` | Example `--mods` |
| --- | --- | --- | --- | --- |
| RNA002 Binary | `prepared002.csv` | `RNA002` | `binary` | `m6A,m5C,pseudoU` |
| RNA002 Multi | `prepared002.csv` | `RNA002` | `multi` | `all` |
| RNA004 Binary | `prepared004.csv` | `RNA004` | `binary` | `m6A,m5C,pseudoU` |
| RNA004 Multi | `prepared004.csv` | `RNA004` | `multi` | `all` |

### 5.1 Signal-only example

```bash
nanoremix predict --input prepared002.csv --output results/rna002_binary \
  --chemistry RNA002 --task binary --mods m6A,m5C,pseudoU \
  --mode thirdgen --strategy s2 \
  --model-root models --model-checksums models/SHA256.json --trust-model-files
```

### 5.2 Signal and sequence fusion example

This example reads an aligned `sequence81` column and writes fusion and both component outputs. It requires the RNA004 Multi and SecondGen packages.

```bash
nanoremix predict --input prepared004_with81.csv --output results/own-rna004-fusion \
  --chemistry RNA004 --task multi --mods all --strategy s2 \
  --data-type biological --sequence-column sequence81 \
  --also-thirdgen --also-secondgen \
  --model-root models --model-checksums models/SHA256.json --trust-model-files
```

To use a separate table of second-generation probabilities, replace `--sequence-column sequence81` with `--second-probabilities second.tsv --join-on record_key`. To perform a trial inference with either command, replace `predict` with `validate` and omit `--output`. For a small trial, point `--input` at a representative subset of already prepared candidate rows. Use a fresh output directory for each prediction.

### 5.3 RNA004 feature examples

The three commands below use the same [artificial feature table](docs/guide_20261104/examples/RNA004_prepared_with81.csv). Install the dependencies and extract the [model packages](#4-install-and-check-the-weights) for the selected route. Use `--trust-model-files` only with [verified assets](SECURITY.md).

**Binary classification.** With RNA004 Binary, score A against m6A and inspect `thirdgen/s2/predictions.tsv` in the output directory.

```bash
nanoremix predict --input docs/guide_20261104/examples/RNA004_prepared_with81.csv \
  --chemistry RNA004 --task binary --mods m6A --mode thirdgen --strategy s2 \
  --model-root models --model-checksums models/SHA256.json --trust-model-files \
  --output results/rna004_binary
```

**Multi-class comparison.** With RNA004 Multi, compare A, m6A and m1A. Match rows by `record_key` across `thirdgen/s1/` and `thirdgen/s2/`.

```bash
nanoremix predict --input docs/guide_20261104/examples/RNA004_prepared_with81.csv \
  --chemistry RNA004 --task multi --targets A,m6A,m1A \
  --mode thirdgen --strategy both \
  --model-root models --model-checksums models/SHA256.json --trust-model-files \
  --output results/rna004_multi
```

**Signal and sequence fusion.** With RNA004 Multi and SecondGen, fuse the two sources using the centered `sequence81` column. The `evidence_source` field in `fused/s2/predictions.tsv` identifies which branches contributed.

```bash
python -m pip install -e '.[models,second]' -c constraints-models.txt
nanoremix predict --input docs/guide_20261104/examples/RNA004_prepared_with81.csv \
  --chemistry RNA004 --task multi --mods all --strategy s2 \
  --mode fused --sequence-column sequence81 \
  --model-root models --model-checksums models/SHA256.json --trust-model-files \
  --output results/rna004_fusion
```

For sequence alone, change the mode to `--mode secondgen`, choose a new output directory and inspect `secondgen/none/predictions.tsv`.

<a id="compare-modes"></a>

### 5.4 Compare evidence modes and strategies

Choose one classification task, then decide which evidence to use. Signal examples use the prediction default `--strategy s2`. Paths are relative to the new `--output` directory.

| Option | Evidence required | Prediction folders |
| --- | --- | --- |
| `--mode thirdgen` | Signal features with weights, or signal probabilities | `thirdgen/s2/` |
| `--mode secondgen` | Center identity plus an 81 nt sequence with the shared model, or 15 sequence probabilities | `secondgen/none/` |
| `--mode fused` | Signal and sequence evidence at the same center | `fused/s2/` |
| `--mode both` | Same inputs as `fused` | `thirdgen/s2/` and `fused/s2/` |

**Try both switches together.** The [artificial RNA004 probability file](docs/guide_20261104/examples/RNA004_both_probabilities.csv) already supplies S1, S2 and all 15 sequence scores. This command needs only the basic installation.

```bash
nanoremix predict \
  --input docs/guide_20261104/examples/RNA004_both_probabilities.csv \
  --chemistry RNA004 --task multi --mods all --input-kind probabilities \
  --mode both --strategy both --output results/compare
find results/compare -name predictions.tsv | sort
```

```text
results/compare/fused/s1/predictions.tsv
results/compare/fused/s2/predictions.tsv
results/compare/thirdgen/s1/predictions.tsv
results/compare/thirdgen/s2/predictions.tsv
```

Use `--mode secondgen` for sequence alone. To also save the sequence branch alongside the two modes above, replace `--mode both` with `--data-type biological --also-thirdgen --also-secondgen` and choose a new output directory. Sequence-only results appear once because S1 and S2 apply to signal. Check `selected_labels_by_mode` in `run_manifest.json` before comparing modes.

**Check the label scope.** For Multi fusion, `--fusion-scope extended` (default) keeps signal-only labels such as RNA004 hm5C, o8G and m1psi. The sequence model contributes to shared comparisons. Use `--fusion-scope common` to restrict the comparison to shared classes. See `evidence_source` per row. The default fusion weights of 1 and 1 and Binary bias of 0 are CLI settings. Report any changes with the validation data used to choose them.

### 5.5 Run an RNA002 example from Step4

Install the RNA002 Multi ZIP and the signal dependencies from [section 4](#4-install-and-check-the-weights). This example converts nine artificial Step4 events into five overlapping candidates. Use the same prepared table with `--task binary --mods all` and the RNA002 Binary ZIP for the three pairwise comparisons.

```bash
nanoremix prepare --input docs/guide_20261104/examples/RNA002_step4.tsv \
  --chemistry RNA002 --format step4 --output results/step4.csv
nanoremix doctor --chemistry RNA002 --task multi --mods all \
  --strategy s2 --data-type synthetic --strict \
  --model-root models --model-checksums models/SHA256.json
nanoremix predict --input results/step4.csv \
  --chemistry RNA002 --task multi --mods all --input-kind features \
  --mode thirdgen --strategy s2 --keep-features \
  --model-root models --model-checksums models/SHA256.json --trust-model-files \
  --output results/step4-multi
cat results/step4-multi/thirdgen/s2/selection_audit.tsv
```

`--keep-features` preserves the Step4 `id` used for the [coordinate join](docs/guide_20261104/PREPROCESSING.md#2-rna002-reference-coordinates-for-fusion). For either kit, check that candidate identifiers and coordinates survive conversion before grouping calls by site.

<a id="interpret-the-output"></a>

## 6. Interpret the output

1. Start with `run_manifest.json`. Confirm the chemistry, task, strategy, evidence modes, class sets, candidate counts and input/model hashes.
2. Read each route's `selection_audit.tsv`. Count accepted `ok` rows, out-of-scope reference families and rejections. For example, `81nt_context_mismatch` indicates that the short and long contexts disagree.
3. Read `predictions.tsv` in the same route folder. `predicted_label` is the accepted call, `prob_<label>` is conditional on the selected classes within the candidate's family, and `evidence_source` identifies the branch or fusion evidence. Rejected rows can retain a `candidate_label` with an empty accepted label.
4. Compare matched routes on `record_key` with a common strategy and label scope. S1/S2 output appears in separate folders. Pure second-generation output is written once under `secondgen/none/`. For site-level summaries, group accepted read-level observations using explicit sample and candidate coordinates and report the coverage and denominator used.

Optionally supply a `--truth-column` for evaluation counts and metrics in the run manifest. The packaged artificial examples check formats and command execution. Biological accuracy and across-tool comparisons require independent evaluation data. [Output and evaluation options](docs/OPTIONS.md)

<a id="site-level-analysis"></a>

### 6.1 From read calls to site estimates

The CLI scores each read at a candidate position. Define the site rule separately for each modification and chemistry. Use the same class list, evidence source and strategy across samples. Save results in a new directory for each run.

**Try a read filter.** This repeats the [binary example](README.md#5-binary-classification) with a minimum confidence of 0.85 and saves only accepted modified calls.

```bash
nanoremix predict --input examples/minimal_binary_probabilities.csv \
  --chemistry RNA004 --task binary --mods m6A \
  --input-kind probabilities --mode thirdgen --strategy s2 \
  --min-confidence 0.85 --output-filter modified \
  --output results/filtered
cat results/filtered/thirdgen/s2/selection_audit.tsv
```

Both example reads cover `site-001`. Before filtering, one of two reads favors m6A. At 0.85, only the m6A call passes. The audit records `below_confidence` for the other read. The fraction changes from 1/2 to 1/1 because the denominator shrank. A single retained read gives very limited evidence about this site. The cutoff here illustrates software behavior.

**Estimate a fraction from accepted labels.**

1. Keep a stable site identifier or join each `record_key` back to its reference, coordinate and strand. Group by sample, reference, position and strand. Count each read once per site and strategy.
2. Use `--output-filter retained` or select `status=ok` from the default output. Count **all** accepted reads in the family, including the unmodified base and competing modifications. For m6A, divide the number called m6A by that total. A modified-only export omits the unmodified part of the denominator.
3. Report total eligible reads, accepted coverage, modified count and fraction. Set minimum coverage and a mark-specific fraction or score cutoff with matched controls. Check agreement across replicates when available. If coverage falls below the required minimum, report insufficient support.

**Run the calculation on the two-read example.** After the [Binary tutorial](README.md#5-binary-classification) and the filter command above, compare the two audit tables. Each contains one observation per read at one site in one sample.

```bash
python - <<'PY'
from pathlib import Path
import pandas as pd

for run in ("quickstart", "filtered"):
    audit = Path("results") / run / "thirdgen/s2/selection_audit.tsv"
    rows = pd.read_csv(audit, sep="\t")
    accepted = rows.loc[rows.status.eq("ok") & rows.center_ref_base.eq("A")]
    if accepted.duplicated(["site_id", "read_id"]).any():
        raise ValueError("Repeated read at this site")
    for site, group in accepted.groupby("site_id"):
        count = group.predicted_label.eq("m6A").sum()
        print(run, site, f"{count}/{len(group)}", f"{count / len(group):.2f}")
PY
```

```text
quickstart site-001 1/2 0.50
filtered site-001 1/1 1.00
```

This is a fraction of accepted calls. To apply it across samples, include sample, reference, position and strand in the grouping and duplicate checks. Report sites with zero accepted coverage as unscored.

When you restrict a Multi analysis to a few labels, `--min-selected-mass` checks how much of the original family probability those labels retained. `--min-confidence` checks the leading probability after selection. Both default to 0.0. A narrow class list can raise conditional confidence even when the selected labels account for little of the original signal.

**Reproduce the site score in Figure 1.** With `--strategy both`, match the same accepted observations across S1 and S2 using `record_key`. For each site, average the per-read probabilities for each class separately within each strategy. Take the geometric mean of the two averages for each class and divide by the sum of these geometric means across the family. If there are no matched reads or that sum is zero, leave the site unscored. This downstream score differs from the fraction of reads assigned a label. The CLI saves the two input tables separately.

## 7. CLI parameters and fusion calculations

To inspect the installed version, run the commands below. The [repository reference index](https://github.com/iris982022/nanoremix_tool_ENG_modified/tree/main/docs/guide_20261104) also contains saved help and catalog files.

```bash
nanoremix predict --help
nanoremix catalog
mkdir -p results
nanoremix catalog > results/catalog.json
for cmd in predict validate catalog doctor prepare
do
  nanoremix "$cmd" --help
done > results/CLI_help.txt
```

- [Full CLI reference](docs/OPTIONS.md) covers global flags, input/output controls, preprocessing, model checks, fusion, filtering and all runtime options.
- [Input contract](docs/INPUTS.md) documents FASTA coordinates, probability axes, identity matching and invalid-row behavior.
- [Example tables](docs/guide_20261104/examples/README.md) include artificial features, probabilities and input conversions.
- [Model assets](docs/MODELS.md) documents the model layout, hash index, dependency versions and scope of preflight checks.

Binary fusion applies a weighted sum of second- and third-generation log-odds, adds the fixed Binary bias, then applies the sigmoid. With both weights set to 1 and zero bias, probabilities of 0.8 and 0.6 combine to approximately 0.857. Multi conditions on the selected reference family and multiplies the weighted probabilities of classes shared by the two branches. The default `extended` mode retains the third-generation mass for classes unique to that branch. `common` restricts selection to classes supported by both. The internal Multi model weights and temperatures are defined by the released manifests.

[Frozen Multi parameters](docs/guide_20261104/frozen_multi_fusion.json) · [Weight hashes](docs/guide_20261104/model_path_mapping.tsv) · [Source provenance](docs/guide_20261104/provenance.json)

[Source notice](NOTICE.md) · [License status](LICENSE)
