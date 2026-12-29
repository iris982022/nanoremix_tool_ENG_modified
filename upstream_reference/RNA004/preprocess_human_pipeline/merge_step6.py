#!/usr/bin/env python3
"""Convert NanoRemix NPZ/CSV or streamed HDF5 features to one Step6 CSV."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd


COORD_COLUMNS = ["read_id", "ref_name", "ref_start", "ref_end", "kmer_length", "strand"]
STAT_COLUMNS = ["mean", "sd", "dwell", "min", "q1", "median", "q3", "max"]
HDF5_SCHEMA = "nanoremix.rna004.features.v1"


def npz_batches(path, chunk_size):
    sidecar = path.with_suffix(".csv")
    if not sidecar.is_file():
        raise FileNotFoundError(f"Missing coordinate sidecar: {sidecar}")
    with np.load(path, allow_pickle=False) as data:
        seq, stat = data["seq"], data["stat"]
    coords = pd.read_csv(sidecar, dtype=str, keep_default_na=False)
    if not set(COORD_COLUMNS) <= set(coords):
        legacy = [str(index) for index in range(6)]
        if coords.columns.tolist() == legacy:
            coords.columns = COORD_COLUMNS
        else:
            raise ValueError(f"Coordinate sidecar lacks required columns: {sidecar}")
    if len(coords) != len(seq) or len(seq) != len(stat):
        raise ValueError(f"Row mismatch for {path}: coords={len(coords)} seq={len(seq)} stat={len(stat)}")
    for start in range(0, len(seq), chunk_size):
        stop = start + chunk_size
        yield coords.iloc[start:stop][COORD_COLUMNS].reset_index(drop=True), seq[start:stop], stat[start:stop]


def hdf5_batches(path, chunk_size):
    try:
        import h5py
    except ImportError as error:
        raise ImportError("HDF5 features require h5py. Install h5py>=3.8,<4 in this environment.") from error
    with h5py.File(path, "r") as store:
        if store.attrs.get("schema") != HDF5_SCHEMA:
            raise ValueError(f"Unsupported HDF5 feature schema in {path}; use the NanoRemix extractor")
        if (not store.attrs.get("complete", False) or store.attrs.get("kmer_length") != 9
                or store.attrs.get("coordinate_system") != "0-based-half-open"
                or store.attrs.get("sequence_columns") != "ACGT"
                or json.loads(store.attrs.get("stat_columns", "[]")) != STAT_COLUMNS):
            raise ValueError(f"Incomplete or incompatible HDF5 feature metadata: {path}")
        reads = store["reads"]
        total = 0
        for name in sorted(reads):
            group = reads[name]
            seq, stat, starts = group["seq"], group["stat"], group["start"]
            rows = len(starts)
            if (starts.shape != (rows,) or starts.dtype.kind not in "iu"
                    or seq.shape != (rows, 9, 4) or stat.shape != (rows, 9, 8)
                    or group.attrs.get("kmer_length") != 9):
                raise ValueError(f"Invalid HDF5 feature array shape or coordinates: {path}/{name}")
            for start in range(0, rows, chunk_size):
                stop = min(start + chunk_size, rows)
                positions = starts[start:stop]
                coords = pd.DataFrame({
                    "read_id": group.attrs["read_id"], "ref_name": group.attrs["ref_name"],
                    "ref_start": positions, "ref_end": positions + 9,
                    "kmer_length": 9, "strand": group.attrs["strand"],
                })
                yield coords, seq[start:stop], stat[start:stop]
            total += rows
        if total != store.attrs.get("feature_rows") or len(reads) != store.attrs.get("read_count"):
            raise ValueError(f"HDF5 feature row or read counts disagree: {path}")


def step6_frame(coords, seq, stat, source):
    rows = len(coords)
    if (seq.shape != (rows, 9, 4) or stat.ndim != 3
            or stat.shape[:2] != (rows, 9) or stat.shape[2] < 6):
        raise ValueError(f"Unexpected feature array shape in {source}")
    if (seq.dtype.kind not in "fiu" or not np.isfinite(seq).all()
            or not np.isin(seq, [0, 1]).all() or not (seq.sum(axis=2) == 1).all()):
        raise ValueError(f"Invalid sequence one-hot values in {source}")
    if (stat.dtype.kind not in "fiu" or not np.isfinite(stat).all()
            or (stat[:, :, 1:3] < 0).any()):
        raise ValueError(f"Invalid signal statistics in {source}")
    coords = coords[COORD_COLUMNS].copy().reset_index(drop=True)
    for column in ("ref_start", "ref_end", "kmer_length"):
        values = pd.to_numeric(coords[column], errors="raise")
        if not np.isfinite(values).all() or (values != np.floor(values)).any():
            raise ValueError(f"Noninteger {column} coordinates in {source}")
        coords[column] = values.astype(np.int64)
    if ((coords.ref_start < 0).any() or not coords.kmer_length.eq(9).all()
            or not coords.ref_end.eq(coords.ref_start + 9).all()
            or not coords.strand.isin(["+", "-"]).all()
            or coords[["read_id", "ref_name"]].isna().any().any()
            or coords[["read_id", "ref_name"]].eq("").any().any()):
        raise ValueError(f"Invalid reference identity, coordinates or strand in {source}")
    sequences = np.asarray(list("ACGU"))[np.argmax(seq, axis=2)]
    coords["sequence_input"] = ["".join(sequence) for sequence in sequences]
    feature_names = [
        f"{metric}_output{position}"
        for position in range(1, 10)
        for metric in ("mean", "std", "median", "length")
    ]
    values = stat[:, :, [0, 1, 5, 2]].reshape(rows, 36)
    return pd.concat([coords, pd.DataFrame(values, columns=feature_names)], axis=1)


def merge(input_dir, output, chunk_size=10000):
    input_dir, output = Path(input_dir), Path(output)
    if chunk_size < 1:
        raise ValueError("Chunk size must be positive")
    files = sorted([*input_dir.glob("split*.npz"), *input_dir.glob("split*.h5")])
    if not files:
        raise RuntimeError(f"No NPZ or HDF5 feature files found in {input_dir}")
    if len({path.stem for path in files}) != len(files):
        raise ValueError("Both NPZ and HDF5 exist for the same split; select one to avoid duplicate rows")
    if output.exists():
        raise FileExistsError(f"Step6 output already exists: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=output.parent, prefix="." + output.name + ".", suffix=".tmp", delete=False) as handle:
        temp = Path(handle.name)
    total = 0
    try:
        with temp.open("w", newline="", encoding="utf-8") as handle:
            for path in files:
                batches = hdf5_batches(path, chunk_size) if path.suffix == ".h5" else npz_batches(path, chunk_size)
                for coords, seq, stat in batches:
                    frame = step6_frame(coords, seq, stat, path)
                    frame.to_csv(handle, index=False, header=total == 0)
                    total += len(frame)
        if not total:
            raise RuntimeError("Feature extraction produced zero rows")
        if output.exists():
            raise FileExistsError(f"Step6 output was created concurrently: {output}")
        temp.replace(output)
    finally:
        if temp.exists():
            temp.unlink()
    print(f"wrote_rows={total} output={output}")
    return total


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--chunk-size", type=int, default=10000,
                        help="Maximum HDF5 windows decoded per output batch")
    args = parser.parse_args(argv)
    merge(args.input_dir, args.output, args.chunk_size)


if __name__ == "__main__":
    main()
