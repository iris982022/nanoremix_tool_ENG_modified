<h1 align="center">NanoRemix</h1>

<p align="center"><strong>Multi-class RNA modification detection from nanopore direct RNA sequencing</strong></p>

<div align="center">

[1. Overview](#1-overview) · [2. Coverage](#2-modification-coverage) · [3. Signal models](#3-signal-models) · [4. Quick start](#4-quick-start) · [5. Parameters](#5-parameters) · [6. Site filtering](#6-site-filtering)

</div>

## 1. Overview

NanoRemix identifies **15 distinct RNA modifications** across A, C, G and U using Oxford Nanopore RNA002 and RNA004 data. At each candidate position, it compares the unmodified base with one or more chemical modifications. For example, the same A site can be tested for m6A alone or scored jointly for A, m6A and m1A without retraining.

![Figure 1. NanoRemix modification coverage, experimental datasets, signal and sequence models, and successive positions of a nucleotide in the RNA004 pore.](docs/figures/figure-1.png)

**Figure 1. NanoRemix framework.** The signal model follows a nucleotide through overlapping pore windows. An optional 81 nt sequence model provides additional evidence for shared classes. The lower right shows the downstream aggregation of read scores by site. [Full resolution](docs/figures/figure-1.png)

## 2. Modification coverage

The multi-class signal models cover **14 modifications on RNA002** and **12 on RNA004**. Eleven are shared. Inosine, f5C and m7G are specific to the RNA002 panel, and Gm is specific to RNA004.

![Signal model coverage by parent base. Both chemistries support m6A, m1A, Am, m5C, hm5C, ac4C, o8G, Ψ, m1Ψ, m5U and Um. RNA002 also supports I, f5C and m7G. RNA004 also supports Gm.](docs/figures/modification-coverage.png)

Dedicated binary models are available for **A vs m6A**, **C vs m5C** and **U vs Ψ**. For I, f5C, Ψ and m1Ψ, use the CLI labels `Inosine`, `FormylC`, `pseudoU` and `m1psi`, respectively. [Complete label list](USER_GUIDE.md#model-coverage)

## 3. Signal models

Each target passes through five overlapping 5-mers in RNA002 or nine overlapping 9-mers in RNA004. NanoRemix uses the mean, median and standard deviation of the current, together with the dwell time in each window.

<p align="center">
  <img src="https://raw.githubusercontent.com/iris982022/nanoremix_tool_ENG_modified/main/docs/figures/figure-2a.png" width="660" alt="Figure 2a. The RNA002 and RNA004 sensing windows and the four measured signal features.">
</p>

*Figure 2a. Nanopore sensing windows and the four signal features.*

**S1** combines the predictions of position-specific classifiers. **S2** scores all windows jointly. S2 had the higher ROC-AUC in each of the six held-out binary comparisons below.

![Held-out binary ROC-AUC for S1 and S2 from Tables 1 and 2. Joint S2 scores range from 0.8509 to 0.9618 across the six comparisons.](docs/figures/binary-roc-auc.png)

*Binary classification on RNA002 and RNA004, Tables 1 and 2. Open circles indicate S1 and filled circles indicate S2.* [Model details and test sets](docs/MODELS.md#binary-strategies-and-sf7)

On the **RNA004 synthetic construct panel**, multi-class accuracy was **96.4%** and macro-F1 was **0.965** (Fig. 4e). The syntheticRNA panel tested whether the model could distinguish two nearby modifications on a single molecule.

## 4. Quick start

Use Python 3.10 or 3.11. This example uses two [precomputed probabilities](examples/minimal_binary_probabilities.csv) at one site and requires no model download.

```bash
git clone https://github.com/iris982022/nanoremix_tool_ENG_modified.git
cd nanoremix_tool_ENG_modified
python -m venv .venv
source .venv/bin/activate
python -m pip install -e .

nanoremix predict --input examples/minimal_binary_probabilities.csv \
  --chemistry RNA004 --task binary --mods m6A \
  --input-kind probabilities --mode thirdgen --strategy s2 \
  --output results/quickstart
cat results/quickstart/thirdgen/s2/predictions.tsv
```

The first read is called **m6A** with confidence 0.90 and the second **A** with confidence 0.80.

For your own reads, [prepare the signal features](USER_GUIDE.md#preprocess-raw-reads), [download the weights](USER_GUIDE.md#4-install-and-check-the-weights) for your chemistry and task, then [run prediction](USER_GUIDE.md#run-predictions).

## 5. Parameters

| Analysis | Options for `nanoremix predict` |
| --- | --- |
| Test m6A against unmodified A | `--task binary --mods m6A` |
| Distinguish m6A from m1A and A | `--task multi --targets A,m6A,m1A` |
| Screen all supported modifications | `--task multi --mods all` |
| Use nanopore signal alone | `--mode thirdgen` |
| Add the centered 81 nt sequence | `--mode fused --sequence-column sequence81` |
| Select a signal model | `--strategy s1` or `--strategy s2` (default) |
| Save S1 and S2 separately | `--strategy both` |

`--mods` adds the matching unmodified bases automatically. With `--targets`, specify every competing label. Confidence depends on this choice. [All options and defaults](docs/OPTIONS.md#predict-and-validate)

## 6. Site filtering

NanoRemix reports **one call per read and candidate position**. Use `--min-confidence` to filter individual calls. To estimate a site fraction, divide reads called for the target modification by all accepted reads at that site, including unmodified reads.

Set minimum coverage and a site fraction or score threshold using matched controls for each modification and chemistry. [Worked example and S1 × S2 site scoring](USER_GUIDE.md#site-level-analysis)

---

[User guide](USER_GUIDE.md) · [Pretrained models](https://github.com/iris982022/nanoremix_tool_ENG/releases/tag/v0.3.0) · [Input formats](docs/INPUTS.md) · [CLI reference](docs/OPTIONS.md) · [Limitations](docs/KNOWN_LIMITATIONS.md) · [License](LICENSE)
