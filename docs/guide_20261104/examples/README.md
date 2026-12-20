# <img src="../../figures/signal.svg" width="38" height="38" align="middle" alt=""> Artificial input examples

Use these artificial inputs to check file formats and try the CLI.

| Files | Format |
| --- | --- |
| [`minimal_binary_probabilities.csv`](../../../examples/minimal_binary_probabilities.csv) | Two RNA004 A observations at one site, with S2 m6A probabilities |
| [`RNA002_prepared_with81.csv`](RNA002_prepared_with81.csv) and [`RNA004_prepared_with81.csv`](RNA004_prepared_with81.csv) | Prepared feature tables with short context, signal descriptors and `sequence81` |
| [`RNA004_binary_both_probabilities.csv`](RNA004_binary_both_probabilities.csv) | Binary precomputed probabilities and the full second-generation class axis |
| [`RNA002_both_probabilities.csv`](RNA002_both_probabilities.csv) and [`RNA004_both_probabilities.csv`](RNA004_both_probabilities.csv) | Multi precomputed probabilities with both branches' complete class axes |
| [`RNA002_step4.tsv`](RNA002_step4.tsv) | RNA002 Step4 input for `prepare` |
| [`RNA004_step6_positive.csv`](RNA004_step6_positive.csv) | Positive-strand RNA004 Step6 input for `prepare` |
| [`RNA004_step6_negative_limitation.csv`](RNA004_step6_negative_limitation.csv) | Negative-strand fixture for testing the legacy converter's rejection |
| [`contexts.fa`](contexts.fa) | Reference sequences matching the example identities and zero-based centers |

[Input formats](../../INPUTS.md) · [Prediction examples](../../../USER_GUIDE.md#run-predictions)
