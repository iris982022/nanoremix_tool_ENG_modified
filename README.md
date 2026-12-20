![NanoRemix — RNA modification calling from direct RNA sequencing. The highlighted A appears in nine overlapping RNA004 windows.](docs/figures/nanoremix.png)

<div align="center">

**[Quick start](#quick-start)** · [Coverage](#modification-coverage) · [Figure 1](#how-it-works) · [Benchmarks](#benchmarks) · [Parameters](#choose-a-run) · [Site filtering](#from-reads-to-sites)

[📖 User guide](USER_GUIDE.md) · [📦 Pretrained models](USER_GUIDE.md#4-install-and-check-the-weights) · [⚙️ CLI reference](docs/OPTIONS.md)

</div>

**NanoRemix** identifies RNA modifications at individual positions on Oxford Nanopore direct RNA reads. It follows the same nucleotide across successive pore windows and scores the chemical forms that can occur at that reference base.

- 🧬 **15 distinct modifications across A, C, G and U.** The signal models cover 14 marks on RNA002 and 12 on RNA004.
- 🔬 **Choose the comparison.** Test A against m6A, include m1A as a competing class, or screen all supported marks without retraining.
- 🧩 **Add sequence context when available.** An optional 81 nt sequence model refines shared classes while preserving signal evidence for marks such as hm5C and o8G.

## Quick start

Try two reads at one site using [bundled probabilities](examples/minimal_binary_probabilities.csv). This example needs no model downloads. Use Python 3.10 or 3.11 for compatibility with the pretrained models.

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

| Read | P(m6A) | Winning label | Confidence | Status |
| --- | ---: | --- | ---: | --- |
| `read-001` | 0.90 | **m6A** | 0.90 | `ok` |
| `read-002` | 0.20 | **A** | 0.80 | `ok` |

The second read favors unmodified A with probability 0.80. [See what changes when you filter the calls](#from-reads-to-sites) or [run the pretrained models on signal features](#run-on-signal-features).

## Modification coverage

**Multi-class signal models** compare the selected labels within each reference family. These are the exact CLI spellings. Each family also includes its unmodified base.

| Base | RNA002 · 5-mer · 14 marks | RNA004 · 9-mer · 12 marks |
| :---: | --- | --- |
| **A** | m6A, m1A, Inosine, Am | m6A, m1A, Am |
| **C** | m5C, hm5C, ac4C, FormylC | m5C, hm5C, ac4C |
| **G** | m7G, o8G | o8G, Gm |
| **U** | pseudoU, m1psi, m5U, Um | pseudoU, m1psi, m5U, Um |

Use `FormylC` for f5C, `pseudoU` for Ψ and `m1psi` for m1Ψ. **Binary** has three dedicated pairs on each chemistry — A/m6A, C/m5C and U/Ψ. Run `nanoremix catalog --chemistry RNA004` to check the available labels for each evidence source.

## How it works

As RNA advances one nucleotide at a time, the target occupies **five positions in RNA002** or **nine in RNA004**. Each window contributes mean current, median current, current standard deviation and dwell length. **S1** combines predictions from individual windows. **S2** learns from all windows together.

![Figure 1 overview. Signal features enter S1 or S2. A centered 81 nt sequence can provide additional evidence. The example shows m6A winning among A, m6A and m1A.](docs/figures/signal-and-sequence.png)

*Adapted from Figure 1. The example scores are illustrative.* The optional sequence branch can use an oriented reference sequence with the candidate at nucleotide 41. No separate short-read experiment is required.

<details>
<summary>🔎 View the complete Figure 1 · modification panels, datasets, model architecture and pore movement</summary>

![Figure 1. Modification coverage and training and test datasets, signal and sequence branches, nine RNA004 pore positions, read-level fusion and downstream site aggregation.](docs/figures/figure-1.png)

[Open the full-resolution figure](docs/figures/figure-1.png)

The lower-right panel shows the study’s downstream S1 × S2 site aggregation. The CLI writes separate read-level results for the two strategies. [Read-to-site analysis](USER_GUIDE.md#site-level-analysis)

</details>

## Benchmarks

On the **RNA004 synthetic construct test set**, the study reports **96.4% multi-class accuracy** and **0.965 macro-F1** (Fig. 4e). The **ivet004** panel covers rare marks, and **syntheticRNA** tests nearby modifications on the same molecule. These results describe specific test panels. Performance on a new sample depends on the mark, chemistry and sample context.

<details>
<summary>📊 Compare S1 and S2 on three held-out binary tasks</summary>

**ROC-AUC** from manuscript Tables 1 and 2, using all four signal descriptors. S1 combines all shifted windows. S2 uses one joint model per pair.

| Chemistry | Strategy | A vs m6A | C vs m5C | U vs Ψ |
| --- | --- | ---: | ---: | ---: |
| RNA002 | S1 | 0.8872 | 0.9223 | 0.9262 |
| RNA002 | **S2** | **0.9083** | **0.9431** | **0.9460** |
| RNA004 | S1 | 0.8381 | 0.9154 | 0.9480 |
| RNA004 | **S2** | **0.8509** | **0.9256** | **0.9618** |

S2 gave the higher ROC-AUC in each of these six comparisons. [Released model details](docs/MODELS.md#binary-strategies-and-sf7) · [Archived S2 scores and sample counts](docs/figures/SF7B.tsv)

</details>

## Choose a run

| Goal | Options for `predict` | Effect |
| --- | --- | --- |
| Test one mark | `--task binary --mods m6A` | Compare A with m6A using the dedicated pair model. |
| Resolve competing marks | `--task multi --targets A,m6A,m1A` | Score exactly these three labels at an A. |
| Screen multiple families | `--task multi --mods m6A,m5C,pseudoU` | Add matching A, C and U controls automatically. |
| Explore the full panel | `--task multi --mods all` | Include all modifications supported by the chosen route. |

Choose **one** of `--mods` and `--targets`. Multi-class probabilities are normalized over the chosen competitors within a family. Changing the list can change confidence even for the same read.

| Evidence | Options | When to use it |
| --- | --- | --- |
| Signal | `--mode thirdgen` | Score prepared nanopore features or their precomputed probabilities. |
| Sequence | `--mode secondgen` | Examine the sequence model on its own. |
| Fusion | `--mode fused` | Combine signal and sequence for the same position and strand. |
| Compare strategies | `--strategy s1`, `s2` (default) or `both` | Use with signal or fusion. `both` saves separate S1 and S2 folders. |

<details>
<summary>⚙️ Tune fusion and inspect both sources</summary>

- **Class coverage.** Multi fusion uses `--fusion-scope extended` by default. On RNA004, hm5C, o8G and m1psi retain their signal probabilities. Choose `--fusion-scope common` to analyze only classes shared by both branches.
- **Relative influence.** `--third-weight` and `--second-weight` both default to `1.0`. Increasing the sequence weight gives the sequence model more influence on shared comparisons. Check changes on matched controls.
- **Compare outputs.** Replace `--mode fused` with `--data-type biological --also-thirdgen --also-secondgen` to save fusion and the supported component predictions together. Use a single routing form per command.

[All options and defaults](docs/OPTIONS.md#predict-and-validate) · [Fusion calculations](USER_GUIDE.md#7-cli-parameters-and-fusion-calculations)

</details>

## Run on signal features

Start with a prepared CSV or TSV containing one row per candidate on each read. For raw data, follow the [preprocessing guide](USER_GUIDE.md#preprocess-raw-reads). The CLI accepts extracted features or probabilities.

| Chemistry | Starting data | Conversion | Prepared context |
| --- | --- | --- | --- |
| RNA002 | FAST5 → Guppy → Tombo | `prepare --format step4` | 9 nt, 5 windows |
| RNA004 | POD5 → Dorado → alignment → Remora | `prepare --format step6` | 17 nt, 9 windows |

The bundled RNA004 Step6 converter requires explicit positive strands. [Strand handling](docs/KNOWN_LIMITATIONS.md) · [Input columns](docs/INPUTS.md) · [Example tables](docs/guide_20261104/examples/README.md)

<details open>
<summary>▶ RNA004 · Run the pretrained m6A classifier</summary>

In the environment from the quick start, install the model dependencies. This repository contains **CLI v0.3.1**. Its [v0.3.0 weights](USER_GUIDE.md#4-install-and-check-the-weights) are hosted in the original NanoRemix release. Download **RNA004 Binary** and extract it at the repository root. Use `--trust-model-files` only with [verified model files](SECURITY.md).

```bash
python -m pip install -e '.[models]' -c constraints-models.txt
nanoremix doctor --chemistry RNA004 --task binary --mods m6A --strategy s2 \
  --data-type synthetic --model-root models --model-checksums models/SHA256.json --strict

nanoremix predict --input docs/guide_20261104/examples/RNA004_prepared_with81.csv \
  --chemistry RNA004 --task binary --mods m6A --mode thirdgen --strategy s2 \
  --model-root models --model-checksums models/SHA256.json --trust-model-files \
  --output results/rna004_binary
```

`doctor --data-type synthetic` checks signal assets only. Replace the artificial example CSV with your prepared table and use a fresh output directory. To check inference first, substitute `validate` for `predict` and omit `--output`.

</details>

<details>
<summary>🧪 RNA004 · Compare A, m6A and m1A with the Multi model</summary>

Install the model dependencies above and extract **RNA004 Multi**. This example writes one set of predictions per strategy.

```bash
nanoremix predict --input docs/guide_20261104/examples/RNA004_prepared_with81.csv \
  --chemistry RNA004 --task multi --targets A,m6A,m1A \
  --mode thirdgen --strategy both \
  --model-root models --model-checksums models/SHA256.json --trust-model-files \
  --output results/rna004_multi
```

Compare `prob_A`, `prob_m6A` and `prob_m1A` for matching `record_key` values in `thirdgen/s1/` and `thirdgen/s2/`.

</details>

<details>
<summary>🧬 RNA004 · Add an 81 nt sequence to the Multi model</summary>

Extract **RNA004 Multi** and **SecondGen**. The bundled example already includes the oriented `sequence81` column.

```bash
python -m pip install -e '.[models,second]' -c constraints-models.txt
nanoremix predict --input docs/guide_20261104/examples/RNA004_prepared_with81.csv \
  --chemistry RNA004 --task multi --mods all --strategy s2 \
  --mode fused --sequence-column sequence81 \
  --model-root models --model-checksums models/SHA256.json --trust-model-files \
  --output results/rna004_fusion
```

Look in `fused/s2/predictions.tsv` for the calls and `evidence_source`. For sequence alone, use `--mode secondgen` with a fresh output directory and read `secondgen/none/predictions.tsv`.

</details>

## From reads to sites

`predictions.tsv` gives the call and class probabilities for each reported observation. Check `selection_audit.tsv` for rejected rows and `run_manifest.json` for settings and input hashes.

| Option | Effect on the quick start |
| --- | --- |
| `--min-confidence 0.85` | Accepts the m6A call at 0.90. Flags the A call at 0.80 as `below_confidence`. |
| `--output-filter retained` | Writes all accepted calls, including unmodified bases. |
| `--output-filter modified` | Writes only accepted modified calls. The audit still contains both reads. |

> [!IMPORTANT]
> **Apply site thresholds separately.** For each sample, position and strand, count accepted reads including unmodified calls. Require adequate coverage and set a modification-fraction or site-score threshold using matched controls for each mark and chemistry. The example 0.85 cutoff applies to individual reads. [Worked example and site aggregation](USER_GUIDE.md#site-level-analysis)

---

[User guide](USER_GUIDE.md) · [CLI reference](docs/OPTIONS.md) · [Model downloads](https://github.com/iris982022/nanoremix_tool_ENG/releases/tag/v0.3.0) · [Limitations](docs/KNOWN_LIMITATIONS.md) · [Verification](verification/README.md) · [License status](LICENSE)
