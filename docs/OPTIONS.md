<h1><img src="figures/controls.svg" width="42" height="42" align="middle" alt=""> Common CLI options</h1>

Use `nanoremix catalog --chemistry RNA004` or `nanoremix catalog --chemistry RNA002` to check supported labels. For the complete option list, run `nanoremix predict --help` or add `--help` to any other command.

<br>

<a id="predict-and-validate"></a>

# 1 · Predict and validate

Both commands run inference on an [input table](INPUTS.md). Use `predict` with a new `--output` directory to save calls. Use `validate` to check the same input and model without saving predictions. The example below uses supplied probabilities and needs no model download.

```bash
nanoremix predict --input examples/minimal_binary_probabilities.csv \
  --chemistry RNA004 --task binary --mods m6A \
  --mode thirdgen --input-kind probabilities --output results/example
```

<br>

<a id="choose-the-comparison"></a>

# 2 · Choose the comparison

| Option | Meaning |
| --- | --- |
| `--task binary` | Test A vs m6A, C vs m5C or U vs pseudoU. You can select multiple pairs. |
| `--task multi` | Compare selected labels within the center base family. |
| `--mods` | Use `all` or a list such as `m6A,m1A` for Multi. Matching unmodified bases are included by default. |
| `--targets` | For Multi, specify the exact list, such as `A,m6A,m1A`. Include A to allow an unmodified call. |

Choose one of `--mods` and `--targets`. With `--targets`, each modification needs another candidate in its family.

<br>

<a id="choose-the-evidence"></a>

# 3 · Choose the evidence

| Option | Values |
| --- | --- |
| `--chemistry` | Specify `RNA002` or `RNA004`. The default `auto` uses the table to infer the kit. |
| `--input-kind` | `features` (default) uses [signal weights](MODELS.md). `probabilities` uses supplied signal scores. |
| `--mode` | `thirdgen` uses signal, `secondgen` uses sequence, `fused` combines them, and `both` writes signal and fused calls separately. |
| `--strategy` | `s1`, `s2` (default) or `both` for separate signal strategies. |

As an alternative to `--mode`, use `--data-type synthetic` for signal or `--data-type biological` for fusion. [Compare outputs](../USER_GUIDE.md#compare-modes)

<br>

<a id="filter-and-export"></a>

# 4 · Filter and export

- `--min-confidence` sets the minimum probability for the winning label.
- `--min-selected-mass` sets the minimum fraction of family probability retained by the selected labels before rescaling.
- `--output-filter` exports all rows (`all`, default), accepted calls (`retained`) or accepted modifications (`modified`).

Both thresholds default to 0 and accept values from 0 to 1. For [site fractions](../README.md#6-from-reads-to-sites), use `status=ok` rows from `selection_audit.tsv` so the denominator includes accepted unmodified reads.
