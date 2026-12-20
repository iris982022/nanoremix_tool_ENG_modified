# <img src="figures/controls.svg" width="42" height="42" align="middle" alt=""> Known limitations

| Topic | Practical constraint |
| --- | --- |
| RNA002 coordinates | Join the Step4 coordinate file by `id`. Event indices and reference positions use different coordinate systems. |
| RNA004 strands | Step6 conversion requires explicit `+` strands and one reference per read. Negative or mixed strands require a validated adapter that orients sequence and signal together. |
| RNA004 regions | Provide intervals of 9-mer start positions. The historical catalog scripts assume known annotations. Across splice junctions, use the correct transcript or a verified CIGAR path. |
| Signal features | Preserve adjacent events and the original signal normalization. The published weights use the full feature set. |
| Site analysis | Confidence depends on the selected labels. [Site estimates](../README.md#6-from-reads-to-sites) require aggregation across reads. |
| Large inputs | `--chunk-size` applies to the main prediction table. FASTA, separate probability tables and preparation may require more memory. |

The bundled examples check software behavior. Evaluate biological accuracy on independently labeled data.

[Preprocessing](../USER_GUIDE.md#preprocess-raw-reads) · [Verification](../verification/README.md)
