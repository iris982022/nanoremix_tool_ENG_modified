<h1><img src="figures/signal.svg" width="42" height="42" align="middle" alt=""> Input formats</h1>

Use a CSV or TSV with a header and a single chemistry. Each row describes **one candidate position on one read**. Prediction tables can be gzip-compressed. If the table has neither a `chemistry` column nor `9mer_final`, set `--chemistry RNA002` or `--chemistry RNA004`.

<br>

<a id="prepared-feature-input"></a>

# 1 · Prepared feature input

Use `--input-kind features` with the [signal models](MODELS.md). Supply `9mer_final` as a sequence or as underscore-separated bases. If present, `center_ref_base` must match its center.

| Example table | Context in `9mer_final` | Signal columns |
| --- | --- | --- |
| [RNA002](guide_20261104/examples/RNA002_prepared_with81.csv) | 9 nt, center at base 5 | 5 windows × 4 values |
| [RNA004](guide_20261104/examples/RNA004_prepared_with81.csv) | 17 nt, center at base 9 | 9 windows × 4 values |

Window 1 uses `mean_output1`, `median_output1`, `std_output1` and `length_output1`. Repeat for each window in order. Preserve the original signal normalization. Values must be finite, with nonnegative standard deviations and lengths.

Use [`nanoremix prepare`](../README.md#42-prepare-model-inputs) for RNA002 Step4 or RNA004 Step6 tables. The Step6 converter requires explicit `+` strands and one reference per read. Negative or mixed strands need a [strand-aware preparation method](KNOWN_LIMITATIONS.md).

For site summaries, include `sample_id`, `read_id`, `reference_name`, `pos` and `strand` in the prepared table. These fields are retained in prediction output. Use a consistent coordinate system for `pos`. The positive-strand RNA004 center is the prepared row's `ref_start + 4`, which is zero-based. [Add site fields to RNA004 input](guide_20261104/PREPROCESSING.md#4-convert-step6-and-prepare-fusion-inputs). Use `--keep-features` to retain additional input columns.

<br>

<a id="precomputed-third-generation-probabilities"></a>

<a id="precomputed-probabilities"></a>

# 2 · Precomputed probabilities

Use `--input-kind probabilities` for signal scores. Include `center_ref_base` when `9mer_final` is absent, including for sequence-only runs. Supply scores between 0 and 1 for each requested strategy.

- **Binary** uses one column per requested modification, such as [`s2_prob_m6A`](../examples/minimal_binary_probabilities.csv).
- **Multi** requires all signal labels even when selecting a subset. Prefix each label in `multi_thirdgen_labels` from `nanoremix catalog` with `s1_prob_` or `s2_prob_`. Each strategy's vector must sum to 1 within `1e-6`. [RNA002 example](guide_20261104/examples/RNA002_both_probabilities.csv) · [RNA004 example](guide_20261104/examples/RNA004_both_probabilities.csv)

<br>

<a id="second-generation-input"></a>

<a id="sequence-input"></a>

# 3 · Sequence input

For `secondgen`, `fused` or `both`, supply one of these sources for the same candidate.

- **Sequence column.** Use `--sequence-column sequence81` with 40 bases on each side of the target. Use A, C, G, T or U. The oriented sequence must match the center base and any short context.
- **FASTA.** Use `--context-fasta`, `--fasta-id-column`, `--center-column` and `--coordinate-base` (`0` or `1`). Coordinates refer to the named record. Use `--strand-column` to reverse-complement `-` windows when needed.
- **Sequence scores.** Supply all 15 `second_prob_<label>` columns listed by `secondgen_labels` in `nanoremix catalog`. Include them inline or use `--second-probabilities second.tsv --join-on record_key` with unique, nonempty keys.

If supplied, `record_key` must be unique per observation, even when several reads cover the same site. Use the same identity keys when joining independent probability tables.
