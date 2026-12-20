<h1 align="center">NanoRemix</h1>

<p align="center"><strong>Binary and multi-class RNA modification detection from nanopore direct RNA sequencing</strong></p>

<div align="center">

[Overview](#1-overview) · [Coverage](#2-modification-coverage) · [Signal models](#3-signal-models) · [Install](#4-quick-start) · [Binary](#5-binary-classification) · [Multi-class](#6-multi-class-analysis) · [Use your data](#7-run-the-trained-models) · [Read the results](#8-from-reads-to-sites)

</div>

## 1. Overview

NanoRemix detects RNA modifications in Oxford Nanopore RNA002 and RNA004 reads. Each input row represents **one candidate position on one read**. Choose one of two classification tasks.

| Question at an RNA004 A position | Task | Possible calls |
| --- | --- | --- |
| Does this position look like m6A or unmodified A? | [Binary](#5-binary-classification) `--task binary --mods m6A` | A, m6A |
| Which form of A best explains this observation? | [Multi-class](#6-multi-class-analysis) `--task multi --mods all` | A, m6A, m1A, Am |

[Install the CLI](#4-quick-start) to try both tasks without weights, or [start with your sequencing data](#7-run-the-trained-models).

![Figure 1. NanoRemix modification coverage, experimental datasets, signal and sequence models, and successive positions of a nucleotide in the RNA004 pore.](docs/figures/figure-1.png)

**Figure 1. NanoRemix framework.** The signal model follows a nucleotide through overlapping pore windows. An optional 81 nt sequence model provides evidence for shared classes. The site scores at lower right require [downstream aggregation](USER_GUIDE.md#site-level-analysis). [Full resolution](docs/figures/figure-1.png)

## 2. Modification coverage

The two Multi signal models cover **15 distinct modifications** in total. Eleven are shared. Each model also includes the four unmodified bases A, C, G and U.

![RNA002 supports 14 modifications, including I, f5C and m7G. RNA004 supports 12, including Gm. The other 11 are shared.](docs/figures/modification-coverage.png)

With `--task multi --mods all --mode thirdgen`, the center base determines how many labels compete on each row.

| Signal model | Full label set | A | C | G | U |
| --- | --- | ---: | ---: | ---: | ---: |
| RNA002 | 14 modifications + 4 bases = **18** | 5 | 5 | 3 | 5 |
| RNA004 | 12 modifications + 4 bases = **16** | 4 | 4 | 3 | 5 |

For I, f5C, Ψ and m1Ψ, the CLI labels are `Inosine`, `FormylC`, `pseudoU` and `m1psi`. [All labels by base and chemistry](USER_GUIDE.md#model-coverage)

## 3. Signal models

Each target passes through five overlapping 5-mers in RNA002 or nine overlapping 9-mers in RNA004. Each window contributes the mean, median and standard deviation of the current, plus dwell time.

<p align="center">
  <img src="docs/figures/figure-2a.png" width="660" alt="Figure 2a. RNA002 and RNA004 sensing windows and the four signal features.">
</p>

*Figure 2a. Nanopore sensing windows and the four signal features.*

**S1** combines predictions from individual window positions. **S2**, the default for prediction, scores all windows jointly. Either strategy works with Binary or Multi. [Model details and test sets](docs/MODELS.md#binary-strategies-and-sf7)

On the synthetic RNA004 panel *ivet004 Construct*, the study reported 96.4% multi-class accuracy and 0.965 macro-F1 (Fig. 4e). These metrics describe that test set.

## 4. Quick start

### 4.1 Install and check the environment

Use Python 3.10 or 3.11. These Bash examples use Python 3.11. If you already have the source, start at the virtual environment step from the repository root. Keep this environment active for subsequent commands.

```bash
git clone https://github.com/iris982022/nanoremix_tool_ENG_modified.git
cd nanoremix_tool_ENG_modified
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
nanoremix --version
nanoremix catalog --chemistry RNA004
```

Expect CLI version `0.3.1`. Use `nanoremix catalog --chemistry RNA002` for the other kit. Each run needs a **new output directory**.

### 4.2 Choose your starting point

```mermaid
flowchart TD
    raw["FAST5 or POD5"] -->|Upstream tools| events["Step4 or Step6"]
    events -->|nanoremix prepare| features["Signal features"]
    features -->|With weights| run["nanoremix predict"]
    probs["Complete precomputed scores"] -->|No weights needed| run
    run --> calls["Read calls and audit"]
```

- **Try the CLI** with the [Binary](#5-binary-classification) or [Multi](#6-multi-class-analysis) examples. Both use artificial probabilities. They demonstrate label selection and filtering without running a trained model.
- **Score your own reads** with the [feature workflow](#7-run-the-trained-models). For raw data, complete the chemistry-specific upstream steps first. `predict` reads tables.

### 4.3 Choose the evidence and strategy

| Option | Values and effects |
| --- | --- |
| `--chemistry` | Use the sequencing kit, `RNA002` or `RNA004`. The default `auto` needs a chemistry column or an unambiguous short context. |
| `--input-kind` | `features` (default) runs the signal model. `probabilities` reads its precomputed scores. |
| `--mode` | `thirdgen` uses signal, `secondgen` uses sequence, `fused` combines them, and `both` saves signal and fused calls separately. |
| `--strategy` | `s1`, `s2` (default) or `both` for separate S1 and S2 outputs. This setting applies to the signal branch. |

Choose **one** of `--mode` and `--data-type`. The latter maps `synthetic` to signal only and `biological` to fusion. For signal-only analysis of a biological sample, use `--mode thirdgen`. Fusion needs sequence evidence for the same center, either an aligned 81 nt sequence with the shared model or all 15 sequence probabilities. [Mode examples and output folders](USER_GUIDE.md#compare-modes) · [All parameters](docs/OPTIONS.md#predict-and-validate)

## 5. Binary classification

**5.1 Select a pair.** Both chemistries support three dedicated comparisons. Use `--mods m6A` for A vs m6A, `--mods m5C` for C vs m5C or `--mods pseudoU` for U vs Ψ. A call of A in the m6A comparison leaves m1A and Am untested.

**5.2 Run the two-read example.** Each row of the [example CSV](examples/minimal_binary_probabilities.csv) gives the center base and the S2 probability of m6A in `s2_prob_m6A`. Within this pair, P(A) = 1 − P(m6A).

```bash
cat examples/minimal_binary_probabilities.csv
nanoremix predict --input examples/minimal_binary_probabilities.csv \
  --chemistry RNA004 --task binary --mods m6A \
  --input-kind probabilities --mode thirdgen --strategy s2 \
  --output results/quickstart
```

**5.3 Check the calls.** For each `status=ok` row, compare `prob_A` and `prob_m6A`. The larger value is the confidence of the winning label.

```bash
cat results/quickstart/thirdgen/s2/predictions.tsv
```

![At site-001, read-001 favors m6A with probability 0.90 and read-002 favors A with probability 0.80.](docs/figures/binary-calls.png)

At `site-001`, `read-001` is called m6A (0.90) and `read-002` is called A (0.80). [See how filtering changes the denominator](#8-from-reads-to-sites).

<details>
<summary>Run all three Binary pairs together</summary>

`--mods all` is equivalent to `--mods m6A,m5C,pseudoU` in Binary. Supply the three corresponding probability columns per requested strategy. The center base selects one pair per row. G has no Binary pair and receives `outside_selected_family` with the default `--canonical matching`.

```bash
nanoremix predict \
  --input docs/guide_20261104/examples/RNA004_binary_both_probabilities.csv \
  --chemistry RNA004 --task binary --mods all \
  --input-kind probabilities --mode thirdgen --strategy s2 \
  --output results/binary-all
cat results/binary-all/thirdgen/s2/selection_audit.tsv
```

</details>

## 6. Multi-class analysis

**6.1 Select the candidates.** Use Multi when several forms of one base are plausible. With `--mods all`, the reference base selects the family. At an RNA004 C position, the candidates are C, m5C, hm5C and ac4C.

**6.2 Run one example per base.** The [input CSV](docs/guide_20261104/examples/RNA004_both_probabilities.csv) supplies complete probability vectors. For each requested signal strategy, a Multi probability table needs all 16 RNA004 or 18 RNA002 signal probabilities, even for a subset. Each vector must sum to 1 within `1e-6`. [Column names](docs/INPUTS.md#precomputed-third-generation-probabilities)

```bash
nanoremix predict \
  --input docs/guide_20261104/examples/RNA004_both_probabilities.csv \
  --chemistry RNA004 --task multi --mods all \
  --input-kind probabilities --mode thirdgen --strategy s2 \
  --output results/multi
cat results/multi/thirdgen/s2/predictions.tsv
```

**6.3 Read the winning label.** Expect m6A, m5C, Gm and pseudoU in row order. Check `center_ref_base`, `status`, `predicted_label` and `confidence`. NanoRemix normalizes the selected probabilities within each row's family.

![The four artificial RNA004 probability rows are called m6A, m5C, Gm and pseudoU with confidences of 0.689, 0.689, 0.697 and 0.680.](docs/figures/multi-calls.png)

**6.4 Restrict the comparison.** Choose either `--mods` or `--targets`. With the default `--canonical matching`, `--mods m6A,m1A` adds A automatically. Multi's `--targets` uses the exact list, so include A explicitly to allow an unmodified call.

```bash
nanoremix predict \
  --input docs/guide_20261104/examples/RNA004_both_probabilities.csv \
  --chemistry RNA004 --task multi --targets A,m6A,m1A \
  --input-kind probabilities --mode thirdgen --strategy s2 \
  --output results/subset
cat results/subset/thirdgen/s2/predictions.tsv
```

For `read-0`, removing Am raises the m6A confidence from **0.689 to 0.697** through renormalization. The C, G and U rows have status `outside_selected_family`. Keep the same competing labels across samples and inspect `selected_family_mass` to see how much of the original family probability remains.

## 7. Run the trained models

Use this workflow to score **signal features**. Steps 7.3 and 7.4 run the released S2 models on the same four artificial RNA004 observations. For your own data, change `--input`, `--chemistry` and `--output` to match your table, kit and a new directory.

### 7.1 Prepare the inputs

| Starting material | First step | Input to `predict` |
| --- | --- | --- |
| RNA002 FAST5 | [Guppy, Tombo and feature extraction](docs/guide_20261104/PREPROCESSING.md#1-rna002-fast5-to-step4) → Step4 TSV → `prepare` | 9 nt context and 20 signal values |
| RNA004 POD5 | [Dorado, alignment and feature extraction](docs/guide_20261104/PREPROCESSING.md#3-rna004-pod5-to-step6) → Step6 CSV → `prepare` | 17 nt context and 36 signal values |
| Prepared CSV or TSV | Check the [feature schema](docs/INPUTS.md#prepared-feature-input), then go to step 7.2 | One row per read and candidate, with `9mer_final` for either kit |

<details>
<summary>Try both table conversions with bundled examples</summary>

```bash
nanoremix prepare --input docs/guide_20261104/examples/RNA002_step4.tsv \
  --chemistry RNA002 --format step4 --output results/prepared002.csv
nanoremix prepare --input docs/guide_20261104/examples/RNA004_step6_positive.csv \
  --chemistry RNA004 --format step6 --output results/prepared004.csv
```

Expect 5 prepared RNA002 rows and 1 RNA004 row. The RNA004 example has a C center. To score it, use `--input results/prepared004.csv` and either Binary `--mods m5C` or Multi `--mods all`. The four-row example below is a separate, already prepared file.

</details>

The legacy RNA004 converter requires explicit positive strands. For negative or mixed strands, see the [strand restrictions](docs/KNOWN_LIMITATIONS.md). Preserve read IDs, sample, reference, position and strand for site analysis. Use a unique `record_key` per observation when joining tables.

### 7.2 Install the model dependencies and check the weights

In the environment from [step 4.1](#41-install-and-check-the-environment), install the pinned model dependencies.

```bash
python -m pip install -e '.[models]' -c constraints-models.txt
```

Download the [RNA004 Binary and Multi ZIPs](USER_GUIDE.md#4-install-and-check-the-weights) to reproduce both examples, or just the ZIP matching your kit and task. Follow the [checksum and extraction commands](USER_GUIDE.md#verify-downloads) to populate `models/`. The CLI uses the original v0.3.0 weights. Run this check for each installed task.

```bash
nanoremix doctor --chemistry RNA004 --task binary --mods all \
  --strategy s2 --data-type synthetic --strict \
  --model-root models --model-checksums models/SHA256.json
nanoremix doctor --chemistry RNA004 --task multi --mods all \
  --strategy s2 --data-type synthetic --strict \
  --model-root models --model-checksums models/SHA256.json
```

Look for `"preflight_passed": true`. Here `synthetic` limits the check to signal assets. If XGBoost cannot load `libomp.dylib` on macOS, [install OpenMP](docs/MODELS.md#install-and-verify) and rerun the check.

Only use `--trust-model-files` with [verified files](SECURITY.md). The `doctor` command checks dependencies and model files. To run inference without saving calls, use `validate`.

<details>
<summary>Test the RNA004 Multi model on four artificial observations</summary>

```bash
nanoremix validate --input docs/guide_20261104/examples/RNA004_prepared_with81.csv \
  --chemistry RNA004 --task multi --mods all \
  --input-kind features --mode thirdgen --strategy s2 \
  --model-root models --model-checksums models/SHA256.json --trust-model-files
```

Expect `"input_rows": 4` and a completed validation. This checks that the input and weights work together. Assess biological accuracy on independent labeled samples.

</details>

### 7.3 Run Binary on features

```bash
nanoremix predict --input docs/guide_20261104/examples/RNA004_prepared_with81.csv \
  --chemistry RNA004 --task binary --mods all \
  --input-kind features --mode thirdgen --strategy s2 \
  --model-root models --model-checksums models/SHA256.json --trust-model-files \
  --output results/features-binary
cat results/features-binary/thirdgen/s2/selection_audit.tsv
```

### 7.4 Run Multi on the same features

```bash
nanoremix predict --input docs/guide_20261104/examples/RNA004_prepared_with81.csv \
  --chemistry RNA004 --task multi --mods all \
  --input-kind features --mode thirdgen --strategy s2 \
  --model-root models --model-checksums models/SHA256.json --trust-model-files \
  --output results/features-multi
cat results/features-multi/thirdgen/s2/predictions.tsv
```

![S2 calls on the same artificial features. Binary calls m6A, m5C, no G pair and pseudoU. Multi calls A, ac4C, G and U.](docs/figures/task-comparison.png)

**Same features, different questions.** On `read-1`, Binary chooses m5C over C. Multi also considers hm5C and ac4C, and calls ac4C. The classifiers are trained separately. These artificial features illustrate the available choices and have no biological truth labels. The earlier probability examples use separate inputs.

For [RNA002](USER_GUIDE.md#55-run-an-rna002-example-from-step4), use the matching RNA002 package. For [signal and sequence fusion](USER_GUIDE.md#53-rna004-feature-examples), add the SecondGen package and use `--mode fused --sequence-column sequence81`. Signal-only mode ignores that column.

<a id="7-from-reads-to-sites"></a>

## 8. From reads to sites

**8.1 Check the run.** Open `run_manifest.json` for settings, label sets and input counts. Under each `<mode>/<strategy>/`, inspect `selection_audit.tsv` for all rows and `predictions.tsv` for the requested export. Use `predicted_label` only where `status=ok`.

**8.2 Try a read filter.** Repeat the two-read Binary example with an illustrative threshold. `--min-confidence` applies to the winning class, including unmodified calls.

```bash
nanoremix predict --input examples/minimal_binary_probabilities.csv \
  --chemistry RNA004 --task binary --mods m6A \
  --input-kind probabilities --mode thirdgen --strategy s2 \
  --min-confidence 0.85 --output-filter retained --output results/retained
cat results/retained/thirdgen/s2/selection_audit.tsv
```

| At `site-001` | m6A calls | All accepted reads | Fraction called m6A |
| --- | ---: | ---: | ---: |
| Before filtering | 1 | 2 | 1/2 |
| After filtering | 1 | 1 | 1/1 |

The A call at 0.80 drops out as `below_confidence`. Only the denominator changed. One accepted read provides little support for a site estimate. The 0.85 cutoff is for this example only.

Use `--output-filter all` (default) for all rows, `retained` for accepted calls or `modified` for accepted modified calls. The audit always keeps all rows. For Multi subsets, [`--min-selected-mass`](USER_GUIDE.md#site-level-analysis) can reject calls that retain too little of the original family probability.

**8.3 Summarize by site.** Count each accepted read once per sample, site, strand, mode and strategy. Include unmodified and competing calls in the denominator. A `modified`-only export loses that denominator. Set coverage and filtering rules with matched controls for each chemistry and modification. [Calculate the fraction and distinguish it from the Figure 1 site score](USER_GUIDE.md#site-level-analysis)

---

[User guide](USER_GUIDE.md) · [Pretrained models](https://github.com/iris982022/nanoremix_tool_ENG/releases/tag/v0.3.0) · [Input formats](docs/INPUTS.md) · [CLI reference](docs/OPTIONS.md) · [Limitations](docs/KNOWN_LIMITATIONS.md) · [License](LICENSE)
