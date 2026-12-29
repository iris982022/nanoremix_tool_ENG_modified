<h1><img src="docs/figures/pore.svg" width="42" height="42" align="middle" alt=""> NanoRemix User Guide</h1>

For a first run, [install NanoRemix](README.md#4-quick-start) and try the [two-read example](README.md#two-read-example). The workflow below starts with FAST5 or POD5. If you already have a prepared feature table or compatible probabilities, start at [Prepare the input table](#3-prepare-the-input-table).

| Starting point | Next step |
| --- | --- |
| RNA002 FAST5 or RNA004 POD5 | Follow [raw-read preprocessing](#preprocess-raw-reads) for your kit. |
| Step4 TSV or Step6 CSV | Run the matching [`nanoremix prepare` command](README.md#prepared-table). |
| Prepared signal features | [Install the matching weights](#4-install-and-check-the-weights), then [run inference](#run-predictions). |
| Precomputed probabilities | Check the [required probability columns](docs/INPUTS.md#precomputed-probabilities), then run with `--input-kind probabilities`. |

1. [Choose a model and evidence route](#1-choose-a-model-and-evidence-route)
2. [Preprocess raw reads](#preprocess-raw-reads)
3. [Prepare the input table](#3-prepare-the-input-table)
4. [Install and check the weights](#4-install-and-check-the-weights)
5. [Run predictions](#run-predictions) · [Compare modes](#compare-modes) · [RNA002 worked example](#55-run-an-rna002-example-from-step4)
6. [Interpret the output](#interpret-the-output) · [Site filtering and aggregation](#site-level-analysis)
7. [Quick references](#7-quick-references)

<br>

<a id="model-coverage"></a>

# 1. Choose a model and evidence route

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

<br>

<a id="preprocess-raw-reads"></a>

# 2. Preprocess raw reads

Run the sequencing tools in their own environments. Keep the reference version, strand, candidate coordinates and read IDs available for joining the generated features. The steps follow the [recommended commands](docs/guide_20261104/PREPROCESSING.md).

## 2.1 RNA002 FAST5 to Step4

1. Basecall with **Guppy** and keep FAST5 output with `--fast5_out`.
2. Split to one read per file with **ont-fast5-api** (`multi_to_single_fast5`).
3. Resquiggle against the matching transcriptome with **Tombo** and **GraphMap**. Check corrected events and failed reads.
4. Run `extract_tombo_step4.py` to write the **Step4** feature TSV and its coordinate file.

Convert the Step4 table to a 9 nt context and 20 signal values per candidate.

```bash
nanoremix prepare --input sample002.step4.feature.tsv \
  --chemistry RNA002 --format step4 --output prepared002.csv
```

Keep the Step4 `id` to [join reference coordinates](docs/guide_20261104/PREPROCESSING.md#2-rna002-reference-coordinates-for-fusion) before extracting an 81 nt sequence. [Step4 example](docs/guide_20261104/examples/RNA002_step4.tsv)

<a id="rna004-pod5-to-step6"></a>

## 2.2 RNA004 POD5 to Step6

1. Basecall POD5 with **Dorado** and `--emit-moves`.
2. Align the reads to the matching reference with `dorado aligner`.
3. Keep primary mapped alignments with MAPQ ≥ 10 using `samtools view -F 2308 -q 10`.
4. Sort by coordinate and index the BAM with `samtools sort` and `samtools index`.
5. Extract 9-mer signal features with **Remora** and `feature_extraction_rna004.py`, which writes each read into `splitN.h5` with its coordinates. Install `h5py>=3.8,<4` in the Remora environment. Candidate regions specify zero-based, half-open intervals of 9-mer start positions. Use `--kmer 9 --step 1` and reads longer than 500 nt.
6. Convert the HDF5 files into the **Step6** CSV with `merge_step6.py`. Each row contains read/reference identity, coordinates, strand, a 9-mer sequence and 36 signal values. [Commands and file formats](docs/guide_20261104/PREPROCESSING.md#3-rna004-pod5-to-step6)

Convert the positive-strand Step6 table to a 17 nt context and 36 signal values per candidate. The zero-based center is `ref_start + 4`.

```bash
nanoremix prepare --input sample004.positive.step6.csv \
  --chemistry RNA004 --format step6 --output prepared004.csv
```

The Step6 converter requires explicit `+` strands and a single reference per read. For negative or mixed strands, use a [strand-aware adapter](docs/KNOWN_LIMITATIONS.md). Across splice junctions, use the matching transcript or a verified CIGAR path for sequence context. [Step6 example](docs/guide_20261104/examples/RNA004_step6_positive.csv)

<br>

# 3. Prepare the input table

Use UTF-8 CSV or TSV with a header. Gzip is supported for prediction tables. Each row is one observation of a candidate center on a particular read. Keep a stable, globally unique `record_key` where possible. Retain `sample_id`, `read_id`, `site_id`, `reference_name`, `pos` and `strand` as needed.

## 3.1 Prepared signal features

| Field | RNA002 | RNA004 |
| --- | --- | --- |
| `9mer_final` | 9 nt, center position 5 | 17 nt, center position 9 |
| `mean_output1` through `mean_outputK` | K=5 | K=9 |
| `median_output1` through `median_outputK` | K=5 | K=9 |
| `std_output1` through `std_outputK` | K=5 | K=9 |
| `length_output1` through `length_outputK` | K=5 | K=9 |

The signal values follow the released models' feature and normalization definitions. Values must be finite, with nonnegative standard deviations and lengths. If present, `center_ref_base` must agree with the central base in `9mer_final`. [RNA002 feature example](docs/guide_20261104/examples/RNA002_prepared_with81.csv) · [RNA004 feature example](docs/guide_20261104/examples/RNA004_prepared_with81.csv)

## 3.2 Precomputed probabilities and sequence input

- With `--input-kind probabilities`, Binary needs one probability field per requested strategy and pair, such as `s2_prob_m6A`. Multi needs the complete chemistry-native axis for each requested strategy, 18 classes for RNA002 or 16 for RNA004. Probabilities are finite in [0,1]. Multi rows sum to 1 within an absolute tolerance of `1e-6`.
- For on-the-fly sequence inference, use `--sequence-column sequence81` or a FASTA with explicit identifiers and coordinates. The sequence must have 40 nucleotides on each side, a matching central base and a central 9/17 nt region consistent with the prepared context.
- For precomputed sequence evidence, supply all 15 `second_prob_<label>` columns inline or use `--second-probabilities second.tsv --join-on record_key`. The independent table needs unique, nonempty identity keys. Use the same candidate definition and reference orientation for both sources. [Sequence input requirements](docs/INPUTS.md#sequence-input)

<br>

# 4. Install and check the weights

Use Python 3.10 or 3.11. Install only the dependencies your input route needs.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[models]' -c constraints-models.txt
```

Use `'.[models,second]'` when you also compute sequence probabilities from 81 nt inputs. To run from precomputed probabilities alone, use `python -m pip install -e .`. On Windows PowerShell, activate the environment with `.\.venv\Scripts\Activate.ps1`.

| Task | RNA002 ZIP | RNA004 ZIP |
| --- | --- | --- |
| Binary | [RNA002 Binary](https://github.com/iris982022/nanoremix_tool_ENG_modified/releases/download/v0.3.1/NanoRemix_v0.3.0_models_RNA002_Binary_20261104.zip) | [RNA004 Binary](https://github.com/iris982022/nanoremix_tool_ENG_modified/releases/download/v0.3.1/NanoRemix_v0.3.0_models_RNA004_Binary_20261104.zip) |
| Multi | [RNA002 Multi](https://github.com/iris982022/nanoremix_tool_ENG_modified/releases/download/v0.3.1/NanoRemix_v0.3.0_models_RNA002_Multi_20261104.zip) | [RNA004 Multi](https://github.com/iris982022/nanoremix_tool_ENG_modified/releases/download/v0.3.1/NanoRemix_v0.3.0_models_RNA004_Multi_20261104.zip) |
| Sequence inference | [Shared SecondGen](https://github.com/iris982022/nanoremix_tool_ENG_modified/releases/download/v0.3.1/NanoRemix_v0.3.0_models_SecondGen_20261104.zip) | Same shared ZIP |

<a id="verify-downloads"></a>

## 4.1 Verify the downloads and extract the weights

For the [two RNA004 feature runs](README.md#5-binary-and-multi-class-prediction), download the two RNA004 ZIPs above and the [release checksum list](https://github.com/iris982022/nanoremix_tool_ENG_modified/releases/download/v0.3.1/NanoRemix_v0.3.0_release_assets_SHA256SUMS_20261104.txt). Save them in `data/downloads/` under the repository root. Start from a clean model directory. On macOS or Linux, run the following block from the repository root. For a single task, keep only its filename in the loop.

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

## 4.2 Check the selected model

Check the RNA004 Binary S2 assets used in the [feature examples](#53-rna004-feature-examples).

```bash
nanoremix doctor --model-root models --model-checksums models/SHA256.json \
  --chemistry RNA004 --task binary --mods m6A --strategy s2 \
  --data-type synthetic --strict
```

For `doctor`, `synthetic` scopes the inventory to third-generation assets. To check fusion with precomputed second-generation probabilities, choose `--data-type biological --second-source probabilities`. For a biological prediction using the signal branch alone, set `--mode thirdgen` on `predict`. [Model selection and setup](docs/MODELS.md)

<br>

<a id="run-predictions"></a>

# 5. Run predictions

The feature format depends on chemistry. The weight ZIP depends on **both** chemistry and task. Use the combinations in this table to select files and arguments.

| Configuration | Prepared input | `--chemistry` | `--task` | Example `--mods` |
| --- | --- | --- | --- | --- |
| RNA002 Binary | `prepared002.csv` | `RNA002` | `binary` | `m6A,m5C,pseudoU` |
| RNA002 Multi | `prepared002.csv` | `RNA002` | `multi` | `all` |
| RNA004 Binary | `prepared004.csv` | `RNA004` | `binary` | `m6A,m5C,pseudoU` |
| RNA004 Multi | `prepared004.csv` | `RNA004` | `multi` | `all` |

## 5.1 Signal-only example

```bash
nanoremix predict --input prepared002.csv --output results/rna002_binary \
  --chemistry RNA002 --task binary --mods m6A,m5C,pseudoU \
  --mode thirdgen --strategy s2 \
  --model-root models --model-checksums models/SHA256.json --trust-model-files
```

## 5.2 Signal and sequence fusion example

This example reads an aligned `sequence81` column and writes fusion and both component outputs. It requires the RNA004 Multi and SecondGen packages.

```bash
nanoremix predict --input prepared004_with81.csv --output results/own-rna004-fusion \
  --chemistry RNA004 --task multi --mods all --strategy s2 \
  --data-type biological --sequence-column sequence81 \
  --also-thirdgen --also-secondgen \
  --model-root models --model-checksums models/SHA256.json --trust-model-files
```

To use a separate table of second-generation probabilities, replace `--sequence-column sequence81` with `--second-probabilities second.tsv --join-on record_key`. To perform a trial inference with either command, replace `predict` with `validate` and omit `--output`. For a small trial, point `--input` at a representative subset of already prepared candidate rows. Use a fresh output directory for each prediction.

## 5.3 RNA004 feature examples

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

## 5.4 Compare evidence modes and strategies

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

## 5.5 Run an RNA002 example from Step4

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

<br>

<a id="interpret-the-output"></a>

# 6. Interpret the output

| File | What to check |
| --- | --- |
| `run_manifest.json` | Confirm the kit, task, strategies, modes and selected labels. |
| `selection_audit.tsv` | Check `status` for each input row, including exclusions. |
| `predictions.tsv` | Read `predicted_label`, `confidence` and `prob_<label>` for accepted calls. |

Compare runs using the same labels and match rows by `record_key`. [Output filters](docs/OPTIONS.md#filter-and-export)

<a id="site-level-analysis"></a>

## 6.1 From read calls to site estimates

For each sample, group `status=ok` calls by reference, coordinate and strand. Count each read once per site, using a fixed set of labels, mode and strategy. The fraction called modification $m$ is

$$
f_m(s)=\frac{N_m(s)}{N_{\mathrm{accepted}}(s)}
$$

The denominator includes accepted unmodified and competing calls for the same base. Report accepted coverage alongside the fraction and leave sites with no accepted reads unscored. [Coordinate fields](docs/INPUTS.md#prepared-feature-input)

<details open>
<summary><strong>Compare read fractions before and after filtering</strong></summary>

Run the [two-read example](README.md#two-read-example), then repeat it with an illustrative confidence cutoff. Use the audit to include all accepted labels in the denominator.

```bash
nanoremix predict --input examples/minimal_binary_probabilities.csv \
  --chemistry RNA004 --task binary --mods m6A \
  --input-kind probabilities --mode thirdgen --strategy s2 \
  --min-confidence 0.85 --output-filter modified \
  --output results/filtered
cat results/filtered/thirdgen/s2/selection_audit.tsv
```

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

The A call at 0.80 falls below the example cutoff of 0.85. The m6A count stays at one while the denominator drops from two reads to one.

</details>

<details open>
<summary><strong>Calculate the S1 × S2 score for the RNA004 A family</strong></summary>

This example matches accepted observations by `record_key` before averaging probabilities. It uses [precomputed Multi scores](docs/guide_20261104/examples/RNA004_both_probabilities.csv).

Let $\bar p_{1,c}$ and $\bar p_{2,c}$ be the S1 and S2 mean probabilities over the same accepted reads for label $c$. Normalize their geometric means across the selected base-family labels $C$.

$$
P_c(s)=\frac{\sqrt{\bar p_{1,c}(s)\,\bar p_{2,c}(s)}}{\sum_{k\in C}\sqrt{\bar p_{1,k}(s)\,\bar p_{2,k}(s)}}
$$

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

For your own data, choose the site keys and probability columns for your selected family. Sites without matched reads are absent. A zero denominator gives `NA`.

</details>

<br>

<a id="7-cli-parameters-and-fusion-calculations"></a>

# 7. Quick references

- [Choose and verify model packages](docs/MODELS.md)
- [Check signal and sequence input columns](docs/INPUTS.md)
- [Choose candidate labels, evidence and filters](docs/OPTIONS.md)
- [Browse example tables](docs/guide_20261104/examples/README.md)

Run `nanoremix predict --help` for all prediction options and `nanoremix catalog` for supported labels.

[Source notice](NOTICE.md) · [License status](LICENSE)
