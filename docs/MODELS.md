<h1><img src="figures/pore.svg" width="42" height="42" align="middle" alt=""> Pretrained models</h1>

NanoRemix v0.3.1 uses the original v0.3.0 weights, hosted in [this repository's v0.3.1 release](https://github.com/iris982022/nanoremix_tool_ENG_modified/releases/tag/v0.3.1). Choose the package for the input you have.

| Input | Weights to download |
| --- | --- |
| Prepared signal features | Match the kit (`RNA002` or `RNA004`) and task (`Binary` or `Multi`). Each package supports S1 and S2. |
| An 81 nt window for sequence inference | Use the shared `SecondGen` package for either kit. |
| Precomputed probabilities | Skip the weights for each branch with [complete scores](INPUTS.md#precomputed-probabilities). |

Fusion uses both sources for the same candidate. For example, a Multi run on RNA004 features and 81 nt sequences uses the RNA004 Multi and SecondGen packages.

<br>

<a id="binary-strategies-and-sf7"></a>

<a id="signal-strategies"></a>

# 1 · Signal strategies

S1 scores each overlapping window separately and combines the predictions. S2, the prediction default, uses all windows and their flanking bases together. Use `--strategy both` to save the two results separately.

<br>

<a id="install-and-verify"></a>

# 2 · Install and verify

Use Python 3.10 or 3.11. [Verify the downloads and extract them](../USER_GUIDE.md#verify-downloads) in the repository root. Keep the files under `models/` with their original names and paths.

For RNA004 Binary signal inference with S2, run the following check.

```bash
python -m pip install -e '.[models]' -c constraints-models.txt
nanoremix doctor --chemistry RNA004 --task binary --mods m6A \
  --strategy s2 --data-type synthetic --strict \
  --model-root models --model-checksums models/SHA256.json
```

For `doctor`, `synthetic` limits the check to signal models. To include sequence inference, install `'.[models,second]'` and use `--data-type biological`. On macOS, if XGBoost reports a missing `libomp.dylib`, install OpenMP with `brew install libomp`.

`doctor` checks files and dependencies. Look for `"preflight_passed": true`.

To run inference without saving predictions, replace `predict` with `validate` in a [prediction example](../README.md#5-binary-and-multi-class-prediction) and omit `--output`. When loading [trusted models](../SECURITY.md), pass `--model-root models --model-checksums models/SHA256.json --trust-model-files`.
