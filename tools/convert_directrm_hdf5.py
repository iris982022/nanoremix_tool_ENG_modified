#!/usr/bin/env python3
"""Convert DirectRM per-reference HDF5 features for NanoRemix RNA004 Step6.

Requires only NumPy and h5py. Supports the DirectRM layout
<reference>:<strand>/<read_id>/{seq,stat,level,bse,start}, with 9-mer windows.
Only positive-strand reads are exported because nanoremix prepare currently
rejects negative strands. Signal values are copied without recalculation.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import tempfile

import h5py
import numpy as np


HDF5_SCHEMA = "nanoremix.rna004.features.v1"
STAT_COLUMNS = ["mean", "sd", "dwell", "min", "q1", "median", "q3", "max"]
DATASET_SHAPES = {"seq": (9, 4), "stat": (9, 8), "level": (9,),
                  "bse": (9, 4), "start": ()}


def read_groups(group):
    """Find read groups, including references whose names contain slashes."""
    if any(isinstance(group.get(name), h5py.Dataset) for name in DATASET_SHAPES):
        for name in DATASET_SHAPES:
            if name not in group or not isinstance(group[name], h5py.Dataset):
                raise ValueError(f"Missing DirectRM dataset {name}: {group.name}")
        yield group
        return
    for name in group:
        child = group[name]
        if not isinstance(child, h5py.Group):
            raise ValueError(f"Unexpected dataset outside a DirectRM read group: {child.name}")
        yield from read_groups(child)


def read_identity(group, ref_type, strand):
    parent, separator, read_id = group.name.lstrip("/").rpartition("/")
    if not separator or not parent or not read_id:
        raise ValueError(f"Cannot recover reference and read ID: {group.name}")
    if ref_type == "genome":
        reference, separator, strand = parent.rpartition(":")
        if not separator or not reference or strand not in {"+", "-"}:
            raise ValueError(
                f"Expected <reference>:<strand>/<read_id>: {group.name}. "
                "For DirectRM --ref_type transcriptome, use --ref-type transcriptome "
                "--strand + only after verifying the alignment orientation."
            )
    else:
        reference = parent
    return read_id, reference, strand


def copy_read(source, target, chunk_size):
    starts = source["start"]
    if starts.ndim != 1 or starts.dtype.kind not in "iu" or not len(starts):
        raise ValueError(f"Expected nonempty integer start coordinates: {source.name}")
    rows = len(starts)
    for name, tail_shape in DATASET_SHAPES.items():
        dataset = source[name]
        if dataset.shape != (rows, *tail_shape) or dataset.dtype.kind not in "fiu":
            raise ValueError(f"Invalid DirectRM {name} shape or dtype: {dataset.name}")
        target.create_dataset(name, shape=dataset.shape, dtype=dataset.dtype, chunks=True)

    tail_starts = np.empty(0, dtype=np.int64)
    tail_seq = np.empty((0, 9, 4), dtype=source["seq"].dtype)
    candidates = 0
    for offset in range(0, rows, chunk_size):
        end = min(offset + chunk_size, rows)
        values = {name: source[name][offset:end] for name in DATASET_SHAPES}
        positions, seq, stat = values["start"], values["seq"], values["stat"]
        if (positions > np.iinfo(np.int64).max - 9).any() or (positions < 0).any():
            raise ValueError(f"Invalid zero-based 9-mer coordinates: {source.name}")
        if (not np.isfinite(seq).all() or not np.isin(seq, [0, 1]).all()
                or not (seq.sum(axis=2) == 1).all()):
            raise ValueError(f"Invalid ACGT one-hot sequence: {source.name}")
        if not np.isfinite(stat).all() or (stat[:, :, 1:3] < 0).any():
            raise ValueError(f"Invalid signal statistics: {source.name}")

        joined_starts = np.concatenate((tail_starts, positions.astype(np.int64)))
        joined_seq = np.concatenate((tail_seq, seq))
        differences = np.diff(joined_starts)
        if (differences <= 0).any():
            raise ValueError(f"Start coordinates must be strictly increasing: {source.name}")
        links = (differences == 1) & (joined_seq[:-1, 1:] == joined_seq[1:, :-1]).all(axis=(1, 2))
        if len(links) >= 8:
            candidates += int(np.lib.stride_tricks.sliding_window_view(links, 8).all(axis=1).sum())
        tail_starts, tail_seq = joined_starts[-8:].copy(), joined_seq[-8:].copy()
        for name, array in values.items():
            target[name][offset:end] = array
    return rows, candidates


def convert(source, output, *, ref_type="genome", strand=None,
            positive_only=False, chunk_size=10000):
    source, output = Path(source), Path(output)
    if chunk_size < 1:
        raise ValueError("Chunk size must be positive")
    if ref_type not in {"genome", "transcriptome"}:
        raise ValueError("Reference type must be genome or transcriptome")
    if ref_type == "transcriptome" and strand != "+":
        raise ValueError("Transcriptome groups lack strand; supply --strand + only for verified positive alignments")
    if ref_type == "genome" and strand is not None:
        raise ValueError("Genome mode reads the stored strand; --strand is only for transcriptome mode")
    if output.exists() or output.is_symlink():
        raise FileExistsError(f"Refusing to overwrite output: {output}")
    report = {"input": str(source), "output": str(output), "read_count": 0,
              "feature_rows": 0, "prepared_candidates": 0,
              "reads_without_complete_context": 0, "skipped_negative_reads": 0}
    seen_reads = set()
    temp = None
    try:
        with h5py.File(source, "r") as original:
            if "schema" in original.attrs:
                raise ValueError("Expected DirectRM HDF5 without schema metadata; NanoRemix files can go directly to Step6")
            output.parent.mkdir(parents=True, exist_ok=True)
            with tempfile.NamedTemporaryFile(dir=output.parent, prefix="." + output.name + ".",
                                             suffix=".tmp", delete=False) as handle:
                temp = Path(handle.name)
            with h5py.File(temp, "w") as converted:
                converted.attrs.update(
                    schema=HDF5_SCHEMA, complete=False, kmer_length=9,
                    coordinate_system="0-based-half-open", sequence_columns="ACGT",
                    stat_columns=json.dumps(STAT_COLUMNS), source_format="DirectRM",
                )
                reads = converted.create_group("reads")
                for group in read_groups(original):
                    read_id, reference, orientation = read_identity(group, ref_type, strand)
                    if orientation == "-":
                        if positive_only:
                            report["skipped_negative_reads"] += 1
                            continue
                        raise ValueError(
                            f"Negative-strand read {group.name}: current nanoremix prepare requires +. "
                            "Use --positive-only to explicitly exclude negative-strand reads."
                        )
                    if read_id in seen_reads:
                        raise ValueError(f"Read ID occurs in multiple reference groups: {read_id}")
                    seen_reads.add(read_id)
                    target = reads.create_group(f"{report['read_count']:012d}")
                    target.attrs.update(read_id=read_id, ref_name=reference, strand="+", kmer_length=9)
                    rows, candidates = copy_read(group, target, chunk_size)
                    report["read_count"] += 1
                    report["feature_rows"] += rows
                    report["prepared_candidates"] += candidates
                    report["reads_without_complete_context"] += int(candidates == 0)
                if not report["prepared_candidates"]:
                    raise ValueError(
                        "No complete model context: need nine consecutive overlapping 9-mer windows "
                        "on positive-strand reads. Run DirectRM with --kmer 9 --step 1 and sufficient "
                        "candidate coverage; conversion cannot recover missing windows."
                    )
                converted.attrs.update(
                    feature_rows=report["feature_rows"], read_count=report["read_count"],
                    conversion_report=json.dumps(report), complete=True,
                )
            if output.exists() or output.is_symlink():
                raise FileExistsError(f"Refusing to overwrite output: {output}")
            temp.replace(output)
    finally:
        if temp is not None and temp.exists():
            temp.unlink()
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path, help="One DirectRM HDF5 split")
    parser.add_argument("--output", required=True, type=Path, help="New splitN.h5 file for Step6")
    parser.add_argument("--ref-type", choices=["genome", "transcriptome"], default="genome",
                        help="Match DirectRM --ref_type (default: genome)")
    parser.add_argument("--strand", choices=["+"], help="Verified alignment strand for transcriptome groups only")
    parser.add_argument("--positive-only", action="store_true",
                        help="Explicitly exclude negative-strand reads in genome mode")
    parser.add_argument("--chunk-size", type=int, default=10000, help="Maximum windows copied per batch")
    args = parser.parse_args(argv)
    if not args.output.name.startswith("split") or args.output.suffix != ".h5":
        parser.error("--output must be named splitN.h5 so merge_step6.py can discover it")
    try:
        report = convert(args.input, args.output, ref_type=args.ref_type, strand=args.strand,
                         positive_only=args.positive_only, chunk_size=args.chunk_size)
    except (ValueError, OSError, KeyError, TypeError) as error:
        parser.exit(2, f"{error}\n")
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
