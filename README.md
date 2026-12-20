<h1 align="center">NanoRemix</h1>

<p align="center"><strong>Multi-class RNA modification detection from nanopore direct RNA sequencing</strong></p>

<div align="center">

[1. Overview](#1-overview) · [2. Coverage](#2-modification-coverage) · [3. Signal models](#3-signal-models) · [4. Quick start](#4-quick-start) · [5. Binary](#5-binary-classification) · [6. Multi](#6-multi-class-analysis) · [7. Site filtering](#7-from-reads-to-sites)

</div>

## 1. Overview

NanoRemix identifies **15 distinct RNA modifications** across A, C, G and U using Oxford Nanopore RNA002 and RNA004 data. Choose a dedicated binary model for one modification or use the multi-class model to distinguish modifications of the same base without retraining.

![Figure 1. NanoRemix modification coverage, experimental datasets, signal and sequence models, and successive positions of a nucleotide in the RNA004 pore.](docs/figures/figure-1.png)

**Figure 1. NanoRemix framework.** The signal model follows a nucleotide through overlapping pore windows. An optional 81 nt sequence model provides additional evidence for shared classes. The lower right shows the downstream aggregation of read scores by site. [Full resolution](docs/figures/figure-1.png)

## 2. Modification coverage

The multi-class signal models cover **14 modifications on RNA002** and **12 on RNA004**. Eleven are shared. Inosine, f5C and m7G are specific to the RNA002 panel, and Gm is specific to RNA004.

![Signal model coverage by parent base. Both chemistries support m6A, m1A, Am, m5C, hm5C, ac4C, o8G, Ψ, m1Ψ, m5U and Um. RNA002 also supports I, f5C and m7G. RNA004 also supports Gm.](docs/figures/modification-coverage.png)

For I, f5C, Ψ and m1Ψ, use the CLI labels `Inosine`, `FormylC`, `pseudoU` and `m1psi`, respectively. [Complete label list](USER_GUIDE.md#model-coverage)

## 3. Signal models

Each target passes through five overlapping 5-mers in RNA002 or nine overlapping 9-mers in RNA004. NanoRemix uses the mean, median and standard deviation of the current, together with the dwell time in each window.

<p align="center">
  <img src="https://raw.githubusercontent.com/iris982022/nanoremix_tool_ENG_modified/main/docs/figures/figure-2a.png" width="660" alt="Figure 2a. The RNA002 and RNA004 sensing windows and the four measured signal features.">
</p>

*Figure 2a. Nanopore sensing windows and the four signal features.*

**S1** combines predictions from individual window positions. **S2**, the default, scores all windows jointly. Use `--strategy both` to save separate S1 and S2 results.

On the RNA004 synthetic construct panel, the study reported **96.4% multi-class accuracy** and **0.965 macro-F1** (Fig. 4e). The syntheticRNA panel tested nearby modifications on the same molecule.

## 4. Quick start

Install the CLI once using Python 3.10 or 3.11. Run the examples from the repository root. Both tutorials use **artificial, precomputed probabilities** so you can inspect the calls without downloading model weights.

```bash
git clone https://github.com/iris982022/nanoremix_tool_ENG_modified.git
cd nanoremix_tool_ENG_modified
python -m venv .venv
source .venv/bin/activate
python -m pip install -e .
nanoremix catalog --chemistry RNA004
```

| What do you want to know? | Start here |
| --- | --- |
| Is this A unmodified or m6A? | [Binary classification](#5-binary-classification) |
| Which of A, m6A, m1A and Am best explains this read? | [Multi-class analysis](#6-multi-class-analysis) |
| How do I score my own sequencing data? | [From reads to sites](#7-from-reads-to-sites) |

## 5. Binary classification

**5.1 Choose a pair.** Binary compares one modification with its unmodified base. Use `--mods m6A` for A vs m6A, `--mods m5C` for C vs m5C or `--mods pseudoU` for U vs Ψ.

**5.2 Score two reads at one A site.** The [example CSV](examples/minimal_binary_probabilities.csv) contains the S2 probability of m6A for each read. NanoRemix calculates the probability of A as 1 − P(m6A).

```bash
nanoremix predict --input examples/minimal_binary_probabilities.csv \
  --chemistry RNA004 --task binary --mods m6A \
  --input-kind probabilities --mode thirdgen --strategy s2 \
  --output results/quickstart
```

**5.3 Read the calls.** Check `status`, then compare `prob_A` and `prob_m6A`. The higher probability determines the call and its confidence.

```bash
cat results/quickstart/thirdgen/s2/predictions.tsv
```

<p align="center">
  <img src="https://raw.githubusercontent.com/iris982022/nanoremix_tool_ENG_modified/main/docs/figures/binary-calls.png" width="860" alt="Binary example at site-001. The first read favors m6A with probability 0.90. The second favors A with probability 0.80.">
</p>

At `site-001`, one of the two reads favors m6A. To test all three pairs in one run, use `--mods m6A,m5C,pseudoU` with [input containing all three scores](docs/guide_20261104/examples/RNA004_binary_both_probabilities.csv). Each read position uses the pair matching its reference base.

## 6. Multi-class analysis

**6.1 Choose the competing labels.** Multi-class classification compares several chemical forms of the same reference base. With `--mods all`, an RNA004 A position can be called A, m6A, m1A or Am. A C position has a different set of candidates.

**6.2 Screen all four base families.** The [RNA004 example](docs/guide_20261104/examples/RNA004_both_probabilities.csv) has one observation per reference base and the complete signal probability vector for each observation.

```bash
nanoremix predict \
  --input docs/guide_20261104/examples/RNA004_both_probabilities.csv \
  --chemistry RNA004 --task multi --mods all \
  --input-kind probabilities --mode thirdgen --strategy s2 \
  --output results/multi
```

**6.3 Inspect the winning label.** Read `center_ref_base`, `predicted_label` and `confidence` together. The highlighted label has the highest probability within its family.

```bash
cat results/multi/thirdgen/s2/predictions.tsv
```

![Multi example. The four RNA004 reads with reference bases A, C, G and U are called m6A, m5C, Gm and pseudoU with confidences 0.689, 0.689, 0.697 and 0.680.](docs/figures/multi-calls.png)

**6.4 Focus on A, m6A and m1A.** Replace `--mods all` with `--targets A,m6A,m1A` and write to a new directory. Include A explicitly so the model can call the unmodified base.

```bash
nanoremix predict \
  --input docs/guide_20261104/examples/RNA004_both_probabilities.csv \
  --chemistry RNA004 --task multi --targets A,m6A,m1A \
  --input-kind probabilities --mode thirdgen --strategy s2 \
  --output results/subset
cat results/subset/thirdgen/s2/predictions.tsv
```

For `read-0`, m6A remains the top label. Its confidence changes from **0.689 to 0.697** because NanoRemix renormalizes the probabilities after excluding Am. The C, G and U rows have status `outside_selected_family`. Use the same label set when comparing samples.

## 7. From reads to sites

**7.1 Prepare signal features.** Follow the [RNA002 or RNA004 workflow](USER_GUIDE.md#preprocess-raw-reads) to produce one row per read and candidate position. Keep read IDs, coordinates and strand.

**7.2 Run the matching model.** [Install the model dependencies and weights](USER_GUIDE.md#4-install-and-check-the-weights) for the chemistry and task. Use [the feature examples](USER_GUIDE.md#53-rna004-feature-examples) with `--mode thirdgen` for signal alone or `--mode fused --sequence-column sequence81` to include an aligned 81 nt sequence.

**7.3 Filter and summarize.** Use `--min-confidence` for individual reads. For each site, divide the number of reads called for the target modification by **all accepted reads**, including unmodified reads. Set minimum coverage and a site fraction or score threshold using matched controls for each modification and chemistry. [Worked filtering example](USER_GUIDE.md#site-level-analysis)

---

[User guide](USER_GUIDE.md) · [Pretrained models](https://github.com/iris982022/nanoremix_tool_ENG/releases/tag/v0.3.0) · [Input formats](docs/INPUTS.md) · [CLI reference](docs/OPTIONS.md) · [Limitations](docs/KNOWN_LIMITATIONS.md) · [License](LICENSE)
