<h1><img src="../figures/signal.svg" width="42" height="42" align="middle" alt=""> RNA002 and RNA004 preprocessing commands</h1>

Replace `/path/to/` placeholders with local paths. Use the reference that matches your samples. Run Guppy, Tombo, Dorado, Remora and NanoRemix in their compatible environments.

<br>

# 1. RNA002 FAST5 to Step4

The template uses Guppy 6.3.8, ont-fast5-api 4.1.1, Tombo 1.0 and GraphMap 0.5.2. It runs basecalling, single-read splitting, resquiggling, a corrected-event readiness check and 5-mer feature extraction in that order. Tombo operates on the single-read files created for this run.

```bash
set -euo pipefail

TASK_PACKAGE_ROOT=/path/to/NanoRemix
TASK002_RAW=/path/to/RNA002_multi_fast5
TASK002_RUN=/path/to/NEW_RNA002_run
TASK002_REF=/path/to/matching_transcriptome.fa
TASK002_PIPE="$TASK_PACKAGE_ROOT/upstream_reference/RNA002"
TASK002_GUPPY=/path/to/guppy-6.3.8/bin/guppy_basecaller
TASK002_FAST5=/path/to/ont-fast5-api-4.1.1-env/bin/multi_to_single_fast5
TASK002_TOMBO=/path/to/tombo1.0-env/bin/tombo
TASK002_GRAPHMAP=/path/to/graphmap-0.5.2/bin/Linux-x64/graphmap
TASK002_PY=/path/to/RNA002-feature-env/bin/python

test -d "$TASK002_RAW"
test -s "$TASK002_REF"
test ! -e "$TASK002_RUN"
mkdir -p "$TASK002_RUN/01_guppy_rna002"

"$TASK002_GUPPY" -i "$TASK002_RAW" -s "$TASK002_RUN/01_guppy_rna002" \
  --flowcell FLO-MIN106 --kit SQK-RNA002 --recursive --fast5_out \
  --device cuda:0 --num_callers 4 --cpu_threads_per_caller 1

mkdir -p "$TASK002_RUN/02_single_fast5"
"$TASK002_FAST5" -i "$TASK002_RUN/01_guppy_rna002/workspace" \
  -s "$TASK002_RUN/02_single_fast5" -t 8 --recursive

mkdir -p "$TASK002_RUN/03_reference"
cp "$TASK002_REF" "$TASK002_RUN/03_reference/transcriptome.fa"
"$TASK002_TOMBO" resquiggle \
  --basecall-group Basecall_1D_000 --basecall-subgroups BaseCalled_template \
  --failed-reads-filename "$TASK002_RUN/03_failed_reads.tsv" \
  "$TASK002_RUN/02_single_fast5" "$TASK002_RUN/03_reference/transcriptome.fa" \
  --graphmap-executable "$TASK002_GRAPHMAP" --processes 8 --align-processes 8 \
  --overwrite --include-event-stdev

"$TASK002_PY" "$TASK002_PIPE/python/validate_tombo_fast5.py" \
  --fast5-dir "$TASK002_RUN/02_single_fast5" --sample-size 2000 \
  --min-ready 10 --min-ready-fraction 0.01

mkdir -p "$TASK002_RUN/04_step4"
rg --files "$TASK002_RUN/02_single_fast5" -g '*.fast5' \
  | LC_ALL=C sort > "$TASK002_RUN/04_step4/fast5.list"
"$TASK002_PY" "$TASK002_PIPE/python/extract_tombo_step4.py" \
  --fast5-list "$TASK002_RUN/04_step4/fast5.list" \
  --output-prefix "$TASK002_RUN/04_step4/sample.step4" \
  --workers 8 --clip 10 --progress-every 10000 --rna
```

The output prefix produces a `.feature.tsv` table and a synchronous `.coordinates.tsv` sidecar. Inspect the failed-read and feature extraction summaries before conversion. Install NanoRemix in a separate environment, then run:

```bash
nanoremix prepare --input /path/to/NEW_RNA002_run/04_step4/sample.step4.feature.tsv \
  --format step4 --chemistry RNA002 --output /path/to/sample002.prepared.csv
```

For large inputs, split by complete reads to preserve adjacent events used in candidate construction.

<br>

# 2. RNA002 reference coordinates for fusion

Join the coordinate sidecar to the candidate's retained middle-row `id`. This example is for a shard that fits in memory. Use the same reference FASTA and record IDs as the resquiggle step.

```python
from pathlib import Path
import pandas as pd

prepared = pd.read_csv('/path/to/sample002.prepared.csv')
coords = pd.read_csv('/path/to/sample.step4.coordinates.tsv', sep='\t')
columns = ['id', 'read_id', 'mapped_strand', 'transcript_id', 'transcript_position0']
if coords['id'].isna().any() or coords['id'].duplicated().any():
    raise ValueError('coordinate id must be nonempty and unique')

payload = coords[columns].rename(columns={
    'read_id': 'context_read_id',
    'mapped_strand': 'context_strand',
    'transcript_id': 'context_reference_name',
    'transcript_position0': 'context_center0',
})
joined = prepared.merge(payload, on='id', how='left', validate='many_to_one', indicator=True)
if not joined['_merge'].eq('both').all():
    raise ValueError('unmatched prepared rows')
joined = joined.drop(columns='_merge')
joined['record_key'] = 'sample002:' + joined['id'].astype(str)
if joined['record_key'].duplicated().any():
    raise ValueError('duplicate record_key')
output = Path('/path/to/sample002.prepared_with_coordinates.csv')
if output.exists():
    raise FileExistsError(output)
joined.to_csv(output, index=False)
```

The joined coordinate is zero-based within the named reference record. Use the mapped strand when the FASTA is in reference orientation. A FASTA already oriented in the read's transcription direction uses its own coordinates and does not need a strand argument.

```bash
nanoremix predict --input /path/to/sample002.prepared_with_coordinates.csv \
  --output /path/to/NEW_002_fused \
  --task multi --chemistry RNA002 --mods all --data-type biological --strategy s2 \
  --context-fasta /path/to/matching_transcriptome.fa \
  --fasta-id-column context_reference_name --center-column context_center0 \
  --coordinate-base 0 --strand-column context_strand \
  --model-root models --model-checksums models/SHA256.json --trust-model-files \
  --on-invalid mark
```

<br>

# 3. RNA004 POD5 to Step6

This template uses Dorado 1.3.0 with `rna004_130bps_hac@v5.2.0` and ont-remora 3.3.0. Install `h5py>=3.8,<4` in the Remora environment. Organize POD5 files under `pod5/split0/`. For multiple splits, repeat the extraction for each split before merging. Use the same reference for the aligner, regions and any later FASTA context extraction.

```bash
set -euo pipefail

TASK_PACKAGE_ROOT=/path/to/NanoRemix
TASK004_RUN=/path/to/NEW_RNA004_run
TASK004_REF=/path/to/matching_genome.fa
TASK004_REGIONS=/path/to/candidate_kmer_start_regions.csv
TASK004_DORADO=/path/to/dorado-1.3.0-linux-x64/bin/dorado
TASK004_MODEL=/path/to/dorado-models/rna004_130bps_hac@v5.2.0
TASK004_LEVELS="$TASK_PACKAGE_ROOT/upstream_reference/RNA004/assets/9mer_levels_v1.txt"
TASK004_PY=/path/to/remora-3.3.0-env/bin/python
TASK004_FEATURE="$TASK_PACKAGE_ROOT/upstream_reference/RNA004/preprocess_pipeline/feature_extraction_rna004.py"
TASK004_MERGE="$TASK_PACKAGE_ROOT/upstream_reference/RNA004/preprocess_human_pipeline/merge_step6.py"

test -d "$TASK004_RUN/pod5/split0"
test -s "$TASK004_REF"
test -s "$TASK004_REGIONS"
test ! -e "$TASK004_RUN/basecall"
mkdir -p "$TASK004_RUN/basecall" "$TASK004_RUN/aligned" "$TASK004_RUN/features" "$TASK004_RUN/step6"

samtools --version > "$TASK004_RUN/samtools.version.txt"

"$TASK004_DORADO" basecaller --device cuda:0 --batchsize 512 --chunksize 2000 \
  --emit-moves --recursive "$TASK004_MODEL" "$TASK004_RUN/pod5/split0" \
  > "$TASK004_RUN/basecall/split0.bam"
samtools quickcheck -v -u "$TASK004_RUN/basecall/split0.bam"

"$TASK004_DORADO" aligner "$TASK004_REF" "$TASK004_RUN/basecall/split0.bam" \
  | samtools view -@ 8 -bh -F 2308 -q 10 - \
  | samtools sort -@ 8 -o "$TASK004_RUN/aligned/split0_sorted.bam" -
samtools quickcheck -v "$TASK004_RUN/aligned/split0_sorted.bam"
samtools index "$TASK004_RUN/aligned/split0_sorted.bam"

"$TASK004_PY" "$TASK004_FEATURE" \
  --pod5_dir "$TASK004_RUN/pod5" --bam "$TASK004_RUN/aligned" \
  --reg "$TASK004_REGIONS" --level "$TASK004_LEVELS" \
  --output "$TASK004_RUN/features" --run-id sample004 \
  --splits 0 --kmer 9 --step 1 --resquiggle True

"$TASK004_PY" "$TASK004_MERGE" --input-dir "$TASK004_RUN/features" \
  --output "$TASK004_RUN/step6/data_df.csv" --chunk-size 10000
```

Regions are a CSV with `seqnames,start,end,strand`. The zero-based interval `[start,end)` enumerates 9-mer left starts. For a target center at position `p`, the nine neighboring 9-mer starts used to build one 17 nt context span `[p-8,p+1)` when all nine are within range. Confirm the coordinate convention and candidate coverage for your reference.

**Feature output and memory use**

The extractor writes `features/split0.h5`. Each read is written as soon as its windows are extracted, keeping feature memory proportional to read size. Candidate indexes, read-ID sets and the BAM/POD5 indexes still consume memory. Actual runtime depends on read length, candidate coverage, Remora and storage performance.

The file contains a `reads` group with numbered subgroups. Each subgroup stores `read_id`, `ref_name`, `strand` and `kmer_length` as attributes. Its datasets are

| Dataset | Shape for N windows | Meaning |
| --- | --- | --- |
| `seq` | N × 9 × 4 | A, C, G, T one-hot sequence |
| `stat` | N × 9 × 8 | mean, sd, dwell, min, q1, median, q3, max |
| `level` | N × 9 | Theoretical k-mer levels |
| `bse` | N × 9 × 4 | Insertion, deletion, mismatch and quality features |
| `start` | N | Zero-based reference starts |

Read and reference names are attributes, so names containing `/` do not create unintended groups. Root attributes record the NanoRemix schema, column order, coordinate convention, completion state and row counts. Coordinates are embedded in HDF5, so this mode needs no coordinate CSV sidecar. This schema is produced by the NanoRemix extractor. An external HDF5 file needs the same schema and metadata before this merger can read it.

`merge_step6.py` reads HDF5 in batches controlled by `--chunk-size`, validates the schema and arrays, and writes the Step6 CSV. It selects mean, sd, median and dwell as `mean_outputN`, `std_outputN`, `median_outputN` and `length_outputN` for positions 1–9. The CSV contains these 36 signal columns alongside `read_id`, `ref_name`, `ref_start`, `ref_end`, `kmer_length`, `strand` and `sequence_input`.

Use a fresh feature directory and a new Step6 output filename for each run. To extract from an existing single-file split, place it at `pod5/split0.pod5`. `--read-ids read_ids.txt` optionally limits extraction to the listed read IDs, one per line. Reads of 500 nt or less are excluded. Reads and splits are processed sequentially.

## 3.1 Reuse DirectRM HDF5 locally

If DirectRM has already extracted features, run [`convert_directrm_hdf5.py`](../../tools/convert_directrm_hdf5.py) on the computer holding the HDF5 files, then run the same NanoRemix Step6 merger. Conversion needs only NumPy and h5py; it needs no POD5, BAM, Remora, GPU or scheduler. The Step6 merger also needs pandas. Run these commands from the repository root:

```bash
python -m pip install 'numpy>=1.24,<3' 'pandas>=2,<3' 'h5py>=3.8,<4'

python tools/convert_directrm_hdf5.py \
  --input directrm_features/split0.h5 \
  --output run004/converted_features/split0.h5

python upstream_reference/RNA004/preprocess_human_pipeline/merge_step6.py \
  --input-dir run004/converted_features --output run004/step6/data_df.csv
```

Repeat conversion for each split using its own `splitN.h5` output name, then merge the converted files together. Keep DirectRM originals and converted files in separate directories. Continue with [Step6 preparation](#4-convert-step6-and-prepare-fusion-inputs).

The supported DirectRM layout is `<reference>:<strand>/<read_id>/{seq,stat,level,bse,start}`, produced with `--ref_type genome`. It uses ACGT one-hot sequence and `stat` columns ordered as mean, sd, dwell, min, q1, median, q3, max. The converter copies all five datasets without recalculating, normalizing or rounding their values. It adds the NanoRemix groups and metadata required by Step6. This supports the supplied DirectRM format; arbitrary external HDF5 schemas are not inferred.

- DirectRM extraction must use **`--kmer 9 --step 1`** and cover the nine consecutive windows needed for each target. Conversion cannot recover windows omitted by `--step 5`, insufficient candidate coverage or extraction errors. It refuses an input with no complete model context.
- Current `nanoremix prepare` accepts only positive strands. Conversion rejects negative-strand reads by default; add **`--positive-only`** to explicitly exclude them. Their count appears in the conversion report.
- For DirectRM `--ref_type transcriptome`, add **`--ref-type transcriptome --strand +`** only after verifying that the input alignments are positive. These files do not store strand, so the converter cannot determine it from HDF5 alone.

The JSON report includes exported reads, feature rows, complete model contexts and excluded negative reads. Reads without a complete context remain in HDF5 and Step6 but do not produce model candidates. No read-length filter is applied because the original read length is not stored in this format. Conversion preserves the extracted data and does not reproduce other filtering or corrections in the NanoRemix extractor.

Use a new output file. The converter reads and writes at most `--chunk-size` windows per batch (default 10000), plus read identifiers and small overlap buffers. Allow disk space for the converted HDF5 as well as the later Step6 CSV. Actual time and storage depend on file size and disk speed; conversion has been tested with artificial HDF5 data, not a real-data performance benchmark.

<br>

# 4. Convert Step6 and prepare fusion inputs

For explicit positive-strand Step6 rows, run:

```bash
nanoremix prepare --input /path/to/positive_step6.csv \
  --chemistry RNA004 --format step6 --output prepared004.csv
```

The converter rejects negative and mixed strands. The catalog-specific `prepare_model_input.py` and `add_splice_aware_context.py` scripts assume known annotations and truth labels. An adapter for other samples must preserve candidate identity and orient the 17 nt context and signal slots together. If 81 nt context crosses a splice junction, use a matching transcript or verified CIGAR-derived path. [Known limitations](../KNOWN_LIMITATIONS.md) · [Prediction commands](../../USER_GUIDE.md#run-predictions)

For downstream site summaries, add the standard metadata names to the positive-strand prepared input. `pos` below is the zero-based target coordinate. Choose a sample identifier appropriate to the input.

```python
import pandas as pd

table = pd.read_csv("prepared004.csv")
table["sample_id"] = "sample004"
table["reference_name"] = table["ref_name"]
table["pos"] = table["ref_start"] + 4
table.to_csv("prepared004_with_sites.csv", index=False)
```

Use `prepared004_with_sites.csv` as the prediction input to retain these fields in the output. For signal and sequence fusion, also supply [matching sequence evidence](../INPUTS.md#sequence-input).
