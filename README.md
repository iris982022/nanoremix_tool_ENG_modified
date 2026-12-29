<p align="center"><img src="docs/figures/nanoremix.svg" width="350" alt="NanoRemix"></p>

**[Install](#41-install-and-check-the-environment)** → **[Prepare input](#42-prepare-model-inputs)** → **[Choose parameters](#43-parameter-selection)** → **[Run](#5-binary-and-multi-class-prediction)** → **[Read results](#6-from-reads-to-sites)**

<a id="1-overview"></a>
<a id="1-model-framework"></a>

# 1 · Model framework

NanoRemix predicts the nucleotide form at **one position on one Oxford Nanopore direct RNA read**. **Binary** compares a modification with its unmodified base. **Multi** compares selected forms of the same base.

<p align="center">
  <img src="docs/figures/model-overview.png" width="680" alt="NanoRemix signal and sequence models with training, synthetic test and biological test data.">
</p>

The signal branch uses pore-current measurements and local sequence. The optional sequence branch uses an **81 nt window** centered on the same position. Fusion combines their probabilities for each read.

<p align="center">
  <img src="docs/figures/overall-workflow.png" width="960" alt="Raw-read preprocessing, signal and sequence inference, per-read fusion and downstream site analysis.">
</p>

<a id="2-modification-coverage"></a>

# 2 · Modification coverage

Across RNA002 and RNA004, the Multi signal models cover **15 distinct modifications**. Coverage depends on the kit. Binary supports **A/m6A, C/m5C and U/pseudoU**.

<p align="center">
  <img src="docs/figures/modification-coverage.png" width="670" alt="Modifications by base and sequencing kit. RNA002 and RNA004 share 11 modifications.">
</p>

Use the [label table](USER_GUIDE.md#model-coverage) or `nanoremix catalog --chemistry RNA004` to select supported names. Figure labels Inos, f5C, pseU and m1Ψ correspond to CLI labels `Inosine`, `FormylC`, `pseudoU` and `m1psi`.

<a id="3-signal-models"></a>

# 3 · Signal models

<p align="center">
  <img src="docs/figures/figure-2a.png" width="850" alt="RNA002 and RNA004 sensing windows with current mean, median, standard deviation and dwell length.">
</p>

Each window supplies four signal values, **mean, median, standard deviation and dwell length**. **S1** combines predictions from individual windows. **S2**, the default, scores the windows jointly.

<a id="4-quick-start"></a>

# 4 · Quick start

## 4.1 Install and check the environment

Use **Python 3.10 or 3.11**. The commands below use Bash. Run them from the repository root after cloning.

```bash
git clone https://github.com/iris982022/nanoremix_tool_ENG_modified.git
cd nanoremix_tool_ENG_modified
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[models]' -c constraints-models.txt
nanoremix --version
```

<a id="two-read-example"></a>

**Check the installation with two reads.** This example uses supplied probabilities and needs no model weights.

```bash
nanoremix predict --input examples/minimal_binary_probabilities.csv \
  --chemistry RNA004 --task binary --mods m6A \
  --input-kind probabilities --mode thirdgen --strategy s2 \
  --output results/quickstart
cat results/quickstart/thirdgen/s2/predictions.tsv
```

Expect `m6A` on `read-001` and `A` on `read-002`. Use a new output directory for each run.

**Install model weights for feature inference.** Download the package matching your kit and task from [Releases](https://github.com/iris982022/nanoremix_tool_ENG_modified/releases/tag/v0.3.1), [verify the ZIPs and extract them](USER_GUIDE.md#verify-downloads) in the repository root. The two feature examples in Section 5 use **RNA004 Binary and RNA004 Multi**. Check these signal models with

```bash
nanoremix doctor --chemistry RNA004 --mods all --strategy s2 \
  --data-type synthetic --strict \
  --model-root models --model-checksums models/SHA256.json
```

Look for `"preflight_passed": true`. [Model setup](docs/MODELS.md#install-and-verify) · [Software environments](environments/README.md)

## 4.2 Prepare model inputs

Choose the workflow for your kit. If you already have a Step4 or Step6 table, go to [4.2.3](#prepared-table). If you have a prepared table, go to [parameter selection](#43-parameter-selection).

<a id="rna002--fast5--step4-tsv"></a>

### 4.2.1 RNA002 · FAST5 → Step4 TSV

| Step | Action | Output |
| :---: | --- | --- |
| 1 | Basecall with **Guppy** using `--fast5_out` | Basecalled FAST5 |
| 2 | Split with **ont-fast5-api** `multi_to_single_fast5` | One FAST5 per read |
| 3 | Resquiggle with **Tombo** and **GraphMap** against the matching transcriptome | Corrected signal events |
| 4 | Run [`extract_tombo_step4.py`](upstream_reference/RNA002/python/extract_tombo_step4.py) | Step4 `.feature.tsv` and `.coordinates.tsv` |

Keep the coordinate file for joining reference positions by `id`. [RNA002 commands](docs/guide_20261104/PREPROCESSING.md#1-rna002-fast5-to-step4)

<a id="rna004--pod5--step6-csv"></a>

### 4.2.2 RNA004 · POD5 → Step6 CSV

| Step | Action | Output |
| :---: | --- | --- |
| 1 | Basecall with **Dorado** using `--emit-moves` | BAM with move tables |
| 2 | Run **Dorado aligner** with the matching reference FASTA | Aligned BAM |
| 3 | Filter with **SAMtools** `view -F 2308 -q 10` | Primary mapped reads with MAPQ ≥ 10 |
| 4 | Sort and index with **SAMtools** | `aligned/split0_sorted.bam` and `.bam.bai` |
| 5 | Run [`feature_extraction_rna004.py`](upstream_reference/RNA004/preprocess_pipeline/feature_extraction_rna004.py) with **Remora** | `features/split0.h5` with features and coordinates |
| 6 | Run [`merge_step6.py`](upstream_reference/RNA004/preprocess_human_pipeline/merge_step6.py) | `step6/data_df.csv` |

For steps 5–6, use your **Remora environment with `h5py>=3.8,<4`**. Store POD5 under `run004/pod5/split0/` or in `run004/pod5/split0.pod5`. The candidate CSV needs `seqnames,start,end,strand`, using zero-based, half-open intervals of **9-mer start positions** on the alignment reference. Cover nine consecutive windows around each target and use reads longer than 500 nt.

```bash
python upstream_reference/RNA004/preprocess_pipeline/feature_extraction_rna004.py \
  --pod5_dir run004/pod5 --bam run004/aligned \
  --reg run004/candidate_kmer_start_regions.csv \
  --level upstream_reference/RNA004/assets/9mer_levels_v1.txt \
  --output run004/features --splits 0 --kmer 9 --step 1 \
  --resquiggle True

python upstream_reference/RNA004/preprocess_human_pipeline/merge_step6.py \
  --input-dir run004/features --output run004/step6/data_df.csv
```

Step6 contains read/reference identity, coordinates, strand, the 9-mer sequence and **36 signal values per row**. Continue with 4.2.3. [Full RNA004 commands and formats](docs/guide_20261104/PREPROCESSING.md#3-rna004-pod5-to-step6)

Already have DirectRM HDF5 features? [Convert them locally](docs/guide_20261104/PREPROCESSING.md#31-reuse-directrm-hdf5-locally) before running Step6.

<a id="prepared-table"></a>
<a id="423-prepared-table"></a>

### 4.2.3 Prepare the model table

Use the command matching your kit.

```bash
nanoremix prepare --input run002/sample.step4.feature.tsv \
  --chemistry RNA002 --format step4 --output prepared002.csv
```

```bash
nanoremix prepare --input run004/step6/data_df.csv \
  --chemistry RNA004 --format step6 --output prepared004.csv
```

The RNA004 converter requires explicit **`+` strands**, one reference per read and consecutive, overlapping 9-mer rows.

| Kit | Context in `9mer_final` | Signal fields |
| --- | --- | --- |
| RNA002 | 9 nt, target at position 5 | 5 positions × 4 values = 20 |
| RNA004 | 17 nt, target at position 9 | 9 positions × 4 values = 36 |

Keep the signal normalization from preprocessing. For site analysis, retain read identity, reference coordinates and strand. [Input requirements](docs/INPUTS.md#prepared-feature-input)

## 4.3 Parameter selection

<a id="①-select-the-comparison"></a>
<a id="②-choose-the-input-and-evidence"></a>

| Choose | Argument | Meaning |
| --- | --- | --- |
| Kit | `--chemistry RNA002` or `RNA004` | Match the sequencing kit and weights |
| Task | `--task binary` or `multi` | Pairwise or multi-class comparison |
| Labels | `--mods m6A` or `--mods all` | Include selected modifications and matching unmodified bases |
| Exact Multi labels | `--targets A,m6A,m1A` | Specify the competing labels instead of `--mods` |
| Evidence | `--mode thirdgen` or `fused` | Signal alone or signal plus sequence |
| Strategy | `--strategy s2`, `s1` or `both` | Joint windows, individual windows or separate results for both |

Include the unmodified base in `--targets` when it is a possible call. Fusion needs matching sequence evidence in addition to signal input. [All evidence modes](USER_GUIDE.md#compare-modes)

<a id="③-filter-and-export"></a>

Use `--min-confidence` to filter calls. `--output-filter retained` exports accepted rows, and `modified` exports accepted modification calls. The audit keeps every input row. [Filtering options](docs/OPTIONS.md#filter-and-export)

<a id="7-run-the-trained-models"></a>
<a id="5-binary-and-multi-class-prediction"></a>
<a id="5-binary-and-multi-class-classification"></a>

# 5 · Run predictions

<p align="center">
  <img src="docs/figures/window-context.svg" width="900" alt="Five overlapping 5-mers form the RNA002 9 nt context. Nine overlapping 9-mers form the RNA004 17 nt context.">
</p>

These examples use the same [four artificial RNA004 observations](docs/guide_20261104/examples/RNA004_prepared_with81.csv). Install the corresponding model packages first. For your data, replace `--input` with your prepared table and match the kit and weights. Load verified weights with `--model-checksums` and `--trust-model-files`.

<a id="5-binary-classification"></a>

## 5.1 Binary

```bash
nanoremix predict --input docs/guide_20261104/examples/RNA004_prepared_with81.csv \
  --chemistry RNA004 --task binary --mods all --mode thirdgen --strategy s2 \
  --model-root models --model-checksums models/SHA256.json --trust-model-files \
  --output results/binary
```

<a id="6-multi-class-analysis"></a>

## 5.2 Multi-class

```bash
nanoremix predict --input docs/guide_20261104/examples/RNA004_prepared_with81.csv \
  --chemistry RNA004 --task multi --mods all --mode thirdgen --strategy s2 \
  --model-root models --model-checksums models/SHA256.json --trust-model-files \
  --output results/multi
```

## 5.3 Signal and sequence fusion

Also install the **SecondGen** package and `'.[models,second]'` dependencies. Supply a `sequence81` column centered on the same candidate, with 40 nt on each side. Run the Multi command above with `--mode fused --sequence-column sequence81` and a new output directory. [Complete fusion example](USER_GUIDE.md#52-signal-and-sequence-fusion-example)

<a id="7-from-reads-to-sites"></a>
<a id="8-from-reads-to-sites"></a>
<a id="6-from-reads-to-sites"></a>

# 6 · Read results

For `--output results/binary --mode thirdgen --strategy s2`, inspect

| File | Contents |
| --- | --- |
| `results/binary/thirdgen/s2/predictions.tsv` | Calls and probabilities for exported rows |
| `results/binary/thirdgen/s2/selection_audit.tsv` | Status of every input row, including exclusions |
| `results/binary/run_manifest.json` | Input, selected labels, modes, model checksums and run settings |

Use **`status=ok`** rows as accepted calls. `predicted_label` is the winning label, and `confidence` is its probability among the selected candidates. Fusion output is under `fused/s2/`. [Output guide](USER_GUIDE.md#interpret-the-output)

To summarize a site, group accepted calls by sample, reference position and strand, and count each read once. The fraction called modified is

$$
f_m(s)=\frac{\text{accepted reads called }m\text{ at site }s}{\text{all accepted reads for that base at site }s}
$$

Include accepted unmodified and competing calls in the denominator. The two-read example gives **1/2 = 0.50** for m6A. Leave sites with no accepted reads unscored.

<a id="63-s1--s2-site-score-figure-1"></a>

[Site calculations and S1 × S2 scoring](USER_GUIDE.md#site-level-analysis)

---

[User guide](USER_GUIDE.md) · [Models](docs/MODELS.md) · [Inputs](docs/INPUTS.md) · [CLI options](docs/OPTIONS.md) · [Preprocessing commands](docs/guide_20261104/PREPROCESSING.md) · [Limitations](docs/KNOWN_LIMITATIONS.md) · [License](LICENSE)
