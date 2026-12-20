<p align="center"><img src="docs/figures/nanoremix.svg" width="350" alt="NanoRemix"></p>

<a id="1-overview"></a>
<a id="1-model-framework"></a>

# 1 · Model framework

## 1.1 Model overview

NanoRemix scores RNA modifications at **one candidate position on one read** from Oxford Nanopore direct RNA sequencing. Binary classification tests a modification against its unmodified base. Multi-class classification compares several forms of the same base.

<p align="center">
  <img src="docs/figures/model-overview.png" width="680" alt="NanoRemix signal and sequence models surrounded by training data and synthetic and biological test sets.">
</p>

The outer ring groups the datasets used for training (blue) and testing on synthetic (orange) and biological (green) samples. The center shows the signal and sequence models and the two signal strategies, S1 and S2.

<br>

## 1.2 Overall workflow

<p align="center">
  <img src="docs/figures/overall-workflow.png" width="960" alt="Signal and sequence classifiers, overlapping RNA004 pore windows, per-read fusion and downstream site scoring.">
</p>

The signal model follows the same nucleotide through overlapping pore windows. An optional sequence model uses an 81 nt window centered on that base. The right panels show how to combine evidence for each read and summarize accepted reads at a site. [View workflow at full size ↗](docs/figures/overall-workflow.png)

<br>

<a id="2-modification-coverage"></a>

# 2 · Modification coverage

The RNA002 and RNA004 Multi signal models cover **15 distinct modifications** across A, C, G and U. The tags `002` and `004` identify the kits that support each modification.

<p align="center">
  <img src="docs/figures/modification-coverage.png" width="806" alt="A, C, G and U structures and modifications by kit. RNA002 and RNA004 share 11 modifications. Inosine, f5C and m7G are specific to RNA002, and Gm is specific to RNA004.">
</p>

**CLI labels**　Inos → `Inosine`　·　f5C → `FormylC`　·　pseU → `pseudoU`　·　m1Ψ → `m1psi`

[View labels by base and kit →](USER_GUIDE.md#model-coverage)

<br>

<a id="3-signal-models"></a>

# 3 · Signal models

<p align="center">
  <img src="docs/figures/figure-2a.png" width="850" alt="RNA002 and RNA004 sensing windows and four signal features.">
</p>

For each 5-mer (RNA002) or 9-mer (RNA004), NanoRemix uses four signal features. The panels on the right show the mean, median and standard deviation of the current, along with the dwell length.

| Stage | What happens at one candidate position |
| --- | --- |
| **Input** | Each row pairs the local sequence (`9mer_final`) with four signal measurements per window. |
| **Model** | S1 combines individual window scores. S2 scores all windows and their flanking bases together. |
| **Output** | For each `status=ok` row in `predictions.tsv`, `predicted_label` gives the winning label and `confidence` gives its probability among the selected candidates. |

<br>

<a id="4-quick-start"></a>

# 4 · Quick start

**[4.1 Install](#41-install-and-check-the-environment)**　→　**[4.2 Prepare inputs](#42-prepare-model-inputs)**　→　**[4.3 Select parameters](#43-parameter-selection)**

## 4.1 Install and check the environment

Use Python 3.10 or 3.11. After installation, run commands from the repository root with a fresh output path each time.

```bash
git clone https://github.com/iris982022/nanoremix_tool_ENG_modified.git
cd nanoremix_tool_ENG_modified
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
nanoremix --version
nanoremix catalog --chemistry RNA004
```

<a id="two-read-example"></a>

<details open>
<summary><strong>Try two reads without downloading weights</strong></summary>

The [example CSV](examples/minimal_binary_probabilities.csv) contains S2 probabilities for two reads at one site.

```bash
nanoremix predict --input examples/minimal_binary_probabilities.csv \
  --chemistry RNA004 --task binary --mods m6A \
  --input-kind probabilities --mode thirdgen --strategy s2 \
  --output results/quickstart
cat results/quickstart/thirdgen/s2/predictions.tsv
```

Expect `m6A` on `read-001` and `A` on `read-002`. [Calculate the site fraction](#6-from-reads-to-sites)

</details>

<details open>
<summary><strong>Install and verify weights for the Section 5 examples</strong></summary>

[Download the RNA004 Binary and Multi packages](USER_GUIDE.md#4-install-and-check-the-weights) and [verify and extract the ZIPs](USER_GUIDE.md#verify-downloads) in the repository root. For a single task, keep only the corresponding task in the loop.

```bash
python -m pip install -e '.[models]' -c constraints-models.txt
for task in binary multi
do
  nanoremix doctor --chemistry RNA004 --task "$task" --mods all \
    --strategy s2 --data-type synthetic --strict \
    --model-root models --model-checksums models/SHA256.json || break
done
```

Check for `"preflight_passed": true` for each task. Here `synthetic` limits `doctor` to signal models. Use `--trust-model-files` only with [verified weights](SECURITY.md). [Model setup and macOS OpenMP](docs/MODELS.md#install-and-verify)

</details>

<br>

## 4.2 Prepare model inputs

Start with the table for your kit. If you already have a Step4 or Step6 file, [convert it to model input](#prepared-table). For a prepared CSV or TSV, [select parameters](#43-parameter-selection).

<a id="rna002--fast5--step4-tsv"></a>

### 4.2.1 RNA002 · FAST5 → Step4 TSV

| Step | Recommended tool | Output |
| :---: | --- | --- |
| 1 | **Guppy** with `--fast5_out` | Basecalled FAST5 files |
| 2 | **ont-fast5-api** · `multi_to_single_fast5` | One FAST5 file per read |
| 3 | **Tombo** with **GraphMap** | Signal aligned to the matching transcriptome |
| **4** | `extract_tombo_step4.py` | **Step4 TSV** with 5-mer features and a separate coordinate file |

<br>

<a id="rna004--pod5--step6-csv"></a>

### 4.2.2 RNA004 · POD5 → Step6 CSV

| Step | Recommended tool | Output |
| :---: | --- | --- |
| 1 | **Dorado** · `basecaller --emit-moves` | Basecalled BAM with move tables |
| 2 | **Dorado** · `aligner` | Reads aligned to the matching reference |
| 3 | **SAMtools** · `view -F 2308 -q 10` | Primary mapped alignments with MAPQ ≥ 10 |
| 4 | **SAMtools** · `sort` and `index` | Coordinate-sorted BAM and its index |
| 5 | **Remora** via `feature_extraction_rna004.py` | 9-mer signal features and matching coordinates |
| **6** | `merge_step6.py` | **Step6 CSV** with 9-mer features and coordinates |

<br>

<a id="prepared-table"></a>

<a id="423-prepared-table"></a>

### 4.2.3 Prepare the model table

Run the command for your kit with the path to your feature table. [Full preprocessing commands](docs/guide_20261104/PREPROCESSING.md)

**RNA002** · Step4 TSV → prepared CSV

```bash
nanoremix prepare --input run002/sample.step4.feature.tsv \
  --chemistry RNA002 --format step4 --output prepared002.csv
```

**RNA004** · Step6 CSV → prepared CSV

```bash
nanoremix prepare --input run004/step6.csv \
  --chemistry RNA004 --format step6 --output prepared004.csv
```

> [!IMPORTANT]
> The Step6 converter requires explicit `+` strands and one reference per read. For negative or mixed strands, use a [strand-aware preparation method](docs/KNOWN_LIMITATIONS.md) that preserves sequence and signal orientation.

Use a CSV or TSV with one row per candidate position on each read. Keep the original signal normalization. Each window has four columns, starting with `mean_output1`, `median_output1`, `std_output1` and `length_output1`.

| Example | `9mer_final` | Window indices |
| --- | --- | --- |
| [RNA002 CSV](docs/guide_20261104/examples/RNA002_prepared_with81.csv) | 9 nt, center at base 5 | 1–5 |
| [RNA004 CSV](docs/guide_20261104/examples/RNA004_prepared_with81.csv) | 17 nt, center at base 9 | 1–9 |

For site analysis, retain sample, read, reference, position and strand. For RNA002, [join coordinates by `id`](docs/guide_20261104/PREPROCESSING.md#2-rna002-reference-coordinates-for-fusion). For positive-strand RNA004 Step6, use `ref_name` and the zero-based center `ref_start + 4`. [Input columns and examples →](docs/INPUTS.md#prepared-feature-input)

<br>

## 4.3 Parameter selection

<a id="①-select-the-comparison"></a>

### 4.3.1 Select the comparison

**Binary** tests a modification against its unmodified base. **Multi** compares the selected forms of one base.

- `--mods` adds matching unmodified bases by default.
- `--targets` specifies the exact Multi labels. Include the unmodified base when it is a possible call.

| Task | Arguments | Comparison |
| --- | --- | --- |
| **Binary** | `--task binary --mods m6A` | A vs m6A |
| **Binary** | `--task binary --mods m6A,m5C` | A vs m6A at A sites, C vs m5C at C sites |
| **Binary** | `--task binary --mods all` | All three pairs, including U vs pseudoU. G has no Binary pair. |
| **Multi** | `--task multi --mods m6A,m1A` | A, m6A and m1A |
| **Multi** | `--task multi --targets m6A,m1A` | Only m6A and m1A. Add `A` to allow an unmodified call. |
| **Multi** | `--task multi --mods all` | All supported labels for the center base. At an RNA004 A in signal mode, these are A, m6A, m1A and Am. |

<a id="②-choose-the-input-and-evidence"></a>

### 4.3.2 Choose the input and evidence

| Parameter | How to choose |
| --- | --- |
| `--chemistry` | Set `RNA002` or `RNA004`. The default `auto` uses the chemistry column or context length. |
| `--input-kind` | `features` (default) uses signal weights. `probabilities` reads [precomputed scores](docs/INPUTS.md#precomputed-probabilities). |
| `--mode` | `thirdgen` uses signal, `secondgen` uses sequence, `fused` combines them, and `both` saves signal and fused calls separately. |
| `--strategy` | `s1` scores individual windows, `s2` (default) scores them jointly, and `both` saves each strategy separately. |

When using precomputed Multi scores, supply the full label set even for a subset. For [sequence evidence](docs/INPUTS.md#sequence-input), use an aligned 81 nt window with the sequence model or all 15 sequence probabilities.

<a id="③-filter-and-export"></a>

### 4.3.3 Filter and export

| Parameter | Effect |
| --- | --- |
| `--min-confidence` | Require a minimum probability for the winning label. |
| `--min-selected-mass` | Require the selected labels to retain a minimum fraction of the family probability before rescaling. |
| `--output-filter` | Export every row (`all`, default), accepted calls (`retained`) or accepted modifications (`modified`). |

Both thresholds range from 0 to 1 and default to 0. `selection_audit.tsv` keeps every input row. [Common options](docs/OPTIONS.md) · [Compare modes](USER_GUIDE.md#compare-modes)

<br>

<a id="7-run-the-trained-models"></a>
<a id="5-binary-and-multi-class-prediction"></a>
<a id="5-binary-and-multi-class-classification"></a>

# 5 · Binary and multi-class classification

<p align="center">
  <img src="docs/figures/window-context.svg" width="900" alt="Aligned windows from the example tables. Five overlapping 5-mers span 9 bases on RNA002. Nine overlapping 9-mers span 17 bases on RNA004. The central A occurs in every window.">
</p>

Each row shows one window around the same target A (teal). In the [RNA002 example](docs/guide_20261104/examples/RNA002_prepared_with81.csv), five overlapping 5-mers span 9 nt. In the [RNA004 example](docs/guide_20261104/examples/RNA004_prepared_with81.csv), nine overlapping 9-mers span 17 nt. Both classifiers use the same prepared input for a given kit.

[Install and verify the weights](#41-install-and-check-the-environment) first. Both commands use the same [four artificial RNA004 observations](docs/guide_20261104/examples/RNA004_prepared_with81.csv). For your own table, change `--input` and match the kit and weights to your data.

<a id="5-binary-classification"></a>

## 5.1 Binary

```bash
nanoremix predict --input docs/guide_20261104/examples/RNA004_prepared_with81.csv \
  --chemistry RNA004 --task binary --mods all --mode thirdgen --strategy s2 \
  --model-root models --model-checksums models/SHA256.json --trust-model-files \
  --output results/binary
cat results/binary/thirdgen/s2/predictions.tsv
```

<br>

<a id="6-multi-class-analysis"></a>

## 5.2 Multi-class

```bash
nanoremix predict --input docs/guide_20261104/examples/RNA004_prepared_with81.csv \
  --chemistry RNA004 --task multi --mods all --mode thirdgen --strategy s2 \
  --model-root models --model-checksums models/SHA256.json --trust-model-files \
  --output results/multi
cat results/multi/thirdgen/s2/predictions.tsv
```

> **Example on `read-1`.** Binary chooses `m5C` over C. Multi also considers hm5C and ac4C and chooses `ac4C`.

<br>

<a id="7-from-reads-to-sites"></a>
<a id="8-from-reads-to-sites"></a>
<a id="6-from-reads-to-sites"></a>

# 6 · From reads to sites

## 6.1 Filter reads

Apply [confidence and label filters](#43-parameter-selection), then keep `status=ok` rows from `selection_audit.tsv`. Count each read once per sample, reference position and strand, separately for each mode and strategy. Choose coverage thresholds using matched controls.

## 6.2 Fraction of reads called modified

At site $s$, divide the number of accepted reads called $m$ by all accepted reads for that base, including unmodified and competing calls.

$$
f_m(s)=\frac{N_m(s)}{N_{\mathrm{accepted}}(s)}
$$

In the [two-read example](#two-read-example), one of two accepted reads is called m6A. The fraction is **1/2 = 0.50**.

<a id="63-s1--s2-site-score-figure-1"></a>

## 6.3 S1 × S2 site score

For each label $c$, let $\bar p_{1,c}$ and $\bar p_{2,c}$ be the S1 and S2 mean probabilities over the same accepted reads. Normalize the geometric means across the selected family $C$.

$$
P_c(s)=\frac{\sqrt{\bar p_{1,c}(s)\,\bar p_{2,c}(s)}}{\sum_{k\in C}\sqrt{\bar p_{1,k}(s)\,\bar p_{2,k}(s)}}
$$

Leave a result unscored if it has no eligible reads or a zero denominator. [Worked calculations →](USER_GUIDE.md#site-level-analysis)

---

[User guide](USER_GUIDE.md) · [Model weights](docs/MODELS.md) · [Input formats](docs/INPUTS.md) · [CLI options](docs/OPTIONS.md) · [Limitations](docs/KNOWN_LIMITATIONS.md) · [License](LICENSE)
