<p align="center"><img src="docs/figures/nanoremix.svg" width="350" alt="NanoRemix"></p>

<a id="1-overview"></a>
<a id="1-model-framework"></a>

# <img src="docs/figures/pore.svg" width="44" height="44" align="middle" alt=""> &#8201;1 · Model framework

NanoRemix scores RNA modifications at **one candidate position on one read** from Oxford Nanopore direct RNA sequencing. The signal model follows a nucleotide through overlapping pore windows. An optional sequence model adds evidence from an 81 nt window centered on the same base.

<p align="center">
  <img src="docs/figures/figure-1.png" width="940" alt="NanoRemix framework with signal and sequence models, per-read predictions and downstream site analysis.">
</p>

The lower left panel follows one nucleotide through nine overlapping RNA004 windows. The panels on the right show how NanoRemix combines signal and sequence evidence for each read and how to summarize those reads at a site. [View full size ↗](docs/figures/figure-1.png)

<br>

<a id="2-modification-coverage"></a>

# <img src="docs/figures/pore.svg" width="44" height="44" align="middle" alt=""> &#8201;2 · Modification coverage

The RNA002 and RNA004 Multi signal models cover **15 distinct modifications** across A, C, G and U. They share 11 modifications. RNA002 supports three additional modifications and RNA004 supports one.

<p align="center">
  <img src="docs/figures/modification-coverage.png" width="900" alt="Both kits support m6A, m1A, Am, m5C, hm5C, ac4C, o8G, pseudoU, m1psi, m5U and Um. Only RNA002 supports Inosine, FormylC and m7G. Only RNA004 supports Gm.">
</p>

**CLI labels**　 I → `Inosine`　 ·　 f5C → `FormylC`　 ·　 Ψ → `pseudoU`　 ·　 m1Ψ → `m1psi`

[View labels by base and kit →](USER_GUIDE.md#model-coverage)

<br>

<a id="3-signal-models"></a>

# <img src="docs/figures/signal.svg" width="44" height="44" align="middle" alt=""> &#8201;3 · Signal models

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

# <img src="docs/figures/controls.svg" width="44" height="44" align="middle" alt=""> &#8201;4 · Quick start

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

Choose the workflow for your kit. The numbers below follow the operations in the example commands. **Step4** and **Step6** name the feature tables that `nanoremix prepare` accepts. Already have a [prepared table](#prepared-table)? Go to [parameter selection](#43-parameter-selection).

<a id="rna002--fast5--step4-tsv"></a>

### 4.2.1 RNA002 · FAST5 → Step4 TSV

| Step | Recommended tool | Result |
| :---: | --- | --- |
| 1 | **Guppy** with `--fast5_out` | Basecalled FAST5 files |
| 2 | **ont-fast5-api** · `multi_to_single_fast5` | One FAST5 file per read |
| 3 | **Tombo** with **GraphMap** | Signal aligned to the matching transcriptome |
| 4 | `extract_tombo_step4.py` | **Step4** TSV with 5-mer features and a separate coordinate file |

<details open>
<summary><strong>RNA002 commands for steps 1–4</strong></summary>

Use a fresh run directory and set the paths for your sample and [upstream tools](docs/guide_20261104/PREPROCESSING.md#1-rna002-fast5-to-step4). The example uses a FLO-MIN106 flow cell and a CUDA device.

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

<br>

<a id="rna004--pod5--step6-csv"></a>

### 4.2.2 RNA004 · POD5 → Step6 CSV

| Step | Recommended tool | Result |
| :---: | --- | --- |
| 1 | **Dorado** · `basecaller --emit-moves` | Basecalled BAM with move tables |
| 2 | **Dorado** · `aligner` | Reads aligned to the matching reference |
| 3 | **SAMtools** · `view` | Primary mapped alignments with MAPQ ≥ 10 |
| 4 | **SAMtools** · `sort` and `index` | Coordinate-sorted BAM and its index |
| 5 | **Remora** via `feature_extraction_rna004.py` | 9-mer signal features and matching coordinates |
| 6 | `merge_step6.py` | **Step6** CSV combining features and coordinates |

<details open>
<summary><strong>RNA004 commands for steps 1–6</strong></summary>

Place one split of POD5 files under `pod5/split0/`. Set the paths for your [Dorado model and Remora environment](docs/guide_20261104/PREPROCESSING.md#3-rna004-pod5-to-step6). The regions CSV uses `seqnames,start,end,strand`. Its zero-based, half-open intervals specify **9-mer start positions**. For a center at 100, use `[92,101)`.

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

> [!IMPORTANT]
> The built-in Step6 converter requires explicit `+` strands and one reference per read. For negative or mixed strands, use a [strand-aware preparation method](docs/KNOWN_LIMITATIONS.md) that preserves sequence and signal orientation.

```bash
nanoremix prepare --input run004/step6.csv \
  --chemistry RNA004 --format step6 --output prepared004.csv
```

<br>

<a id="prepared-table"></a>

### 4.2.3 Prepared table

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

Choose `binary` for modified vs unmodified or `multi` for competing forms of one base. With `--mods`, matching unmodified bases are included by default. For an exact Multi comparison, use `--targets` and list every candidate, including any unmodified base.

| Task | Arguments | Comparison |
| --- | --- | --- |
| **Binary** | `--task binary --mods m6A` | A vs m6A |
| | `--task binary --mods m6A,m5C` | A vs m6A at A sites, C vs m5C at C sites |
| | `--task binary --mods all` | All three pairs, including U vs pseudoU. G has no Binary pair. |
| **Multi** | `--task multi --mods m6A,m1A` | A, m6A and m1A |
| | `--task multi --targets m6A,m1A` | Only m6A and m1A. Add `A` to allow an unmodified call. |
| | `--task multi --mods all` | All supported labels for the center base. At an RNA004 A in signal mode, these are A, m6A, m1A and Am. |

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

# <img src="docs/figures/controls.svg" width="44" height="44" align="middle" alt=""> &#8201;5 · Binary and multi-class classification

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

# <img src="docs/figures/signal.svg" width="44" height="44" align="middle" alt=""> &#8201;6 · From reads to sites

## 6.1 Filter reads

Apply [confidence and label filters](#43-parameter-selection), then keep `status=ok` rows from `selection_audit.tsv`. Count each read once per sample, reference position and strand, separately for each mode and strategy. Choose coverage thresholds using matched controls.

## 6.2 Fraction of reads called modified

At site $s$, divide the number of accepted reads called $m$ by all accepted reads for that base, including unmodified and competing calls.

$$
f_m(s)=\frac{N_m(s)}{N_{\mathrm{accepted}}(s)}
$$

<p align="center">
  <img src="docs/figures/read-filter.svg" width="880" alt="At site-001, the m6A call has confidence 0.90 and the A call has confidence 0.80. An illustrative minimum confidence of 0.85 excludes the A call. The m6A fraction changes from 1/2 to 1/1.">
</p>

**Filtering example.** In the [two-read example](#two-read-example), `--min-confidence 0.85` excludes the A call. The m6A count stays at one, while accepted coverage drops from two reads to one. The cutoff illustrates how filtering changes the denominator.

<a id="63-s1--s2-site-score-figure-1"></a>

## 6.3 S1 × S2 site score

For each label $c$, let $\bar p_{1,c}$ and $\bar p_{2,c}$ be the S1 and S2 mean probabilities over the same accepted reads. Normalize the geometric means across the selected family $C$.

$$
P_c(s)=\frac{\sqrt{\bar p_{1,c}(s)\,\bar p_{2,c}(s)}}{\sum_{k\in C}\sqrt{\bar p_{1,k}(s)\,\bar p_{2,k}(s)}}
$$

Leave a result unscored if it has no eligible reads or a zero denominator. [Worked calculations →](USER_GUIDE.md#site-level-analysis)

---

[User guide](USER_GUIDE.md) · [Model weights](docs/MODELS.md) · [Input formats](docs/INPUTS.md) · [CLI options](docs/OPTIONS.md) · [Limitations](docs/KNOWN_LIMITATIONS.md) · [License](LICENSE)
