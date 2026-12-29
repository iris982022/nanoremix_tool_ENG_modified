"""Verify the DirectRM bridge against its HDF5 contract and real downstream tools."""

import importlib.util
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

from nanoremix.cli import main as nanoremix_main


h5py = pytest.importorskip("h5py")
ROOT = Path(__file__).resolve().parents[1]


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


CONVERT = load("directrm_bridge", "tools/convert_directrm_hdf5.py")
MERGE = load("directrm_step6", "upstream_reference/RNA004/preprocess_human_pipeline/merge_step6.py")


def add_read(store, reference="ref/alpha:segment:+", read_id="read-one", step=1, windows=9):
    # DirectRM's dataset order, shapes and group names, with distinct values for
    # every base/metric so a swapped column or shifted window is observable.
    bases = np.asarray(list("ACGTACGTTGCAACGTA" * 4))
    encoded = np.eye(4)[np.asarray(["ACGT".index(base) for base in bases])]
    offsets = np.arange(windows) * step
    stats = np.arange(len(bases) * 8, dtype=np.float64).reshape(-1, 8) / 10
    group = store.require_group(reference).create_group(read_id)
    group.create_dataset("seq", data=np.stack([encoded[i:i + 9] for i in offsets]))
    group.create_dataset("stat", data=np.stack([stats[i:i + 9] for i in offsets]))
    group.create_dataset("level", data=np.arange(windows * 9, dtype=np.float64).reshape(windows, 9))
    errors = np.zeros((windows, 9, 4), dtype=np.float64)
    errors[:, :, 3] = np.nan  # DirectRM may produce this for constant quality.
    group.create_dataset("bse", data=errors)
    group.create_dataset("start", data=offsets.astype(np.int64) + 100)
    return group


@pytest.mark.parametrize("chunk_size", [1, 4, 10000])
def test_directrm_conversion_through_step6_and_prepare(tmp_path, chunk_size):
    source = tmp_path / "directrm.h5"
    with h5py.File(source, "w") as store:
        add_read(store)
    original = source.read_bytes()
    output = tmp_path / "converted/split0.h5"
    report = CONVERT.convert(source, output, chunk_size=chunk_size)
    assert report["feature_rows"] == 9 and report["prepared_candidates"] == 1
    assert report["reads_without_complete_context"] == 0
    with h5py.File(source) as before, h5py.File(output) as after:
        assert after.attrs["complete"]
        group = after["reads/000000000000"]
        assert group.attrs["ref_name"] == "ref/alpha:segment"
        assert group.attrs["read_id"] == "read-one" and group.attrs["strand"] == "+"
        for name in ("seq", "stat", "level", "bse", "start"):
            expected = before[f"ref/alpha:segment:+/read-one/{name}"]
            assert group[name].dtype == expected.dtype
            np.testing.assert_array_equal(group[name][:], expected[:])
    csv = tmp_path / "step6.csv"
    assert MERGE.merge(output.parent, csv, chunk_size=2) == 9
    step6 = pd.read_csv(csv)
    assert list(step6.sequence_input[:2]) == ["ACGUACGUU", "CGUACGUUG"]
    for position in range(1, 10):
        for metric, column in (("mean", 0), ("std", 1), ("median", 5), ("length", 2)):
            assert step6.loc[0, f"{metric}_output{position}"] == pytest.approx(((position - 1) * 8 + column) / 10)
    prepared = tmp_path / "prepared.csv"
    assert nanoremix_main(["prepare", "--input", str(csv), "--chemistry", "RNA004",
                           "--format", "step6", "--output", str(prepared)]) == 0
    table = pd.read_csv(prepared)
    assert len(table) == report["prepared_candidates"]
    assert table.loc[0, "9mer_final"].replace("_", "") == "ACGUACGUUGCAACGUA"
    assert source.read_bytes() == original


def test_transcriptome_requires_explicit_verified_strand(tmp_path):
    source, output = tmp_path / "directrm.h5", tmp_path / "split0.h5"
    with h5py.File(source, "w") as store:
        add_read(store, reference="stat")
    with pytest.raises(ValueError, match="--strand"):
        CONVERT.convert(source, output, ref_type="transcriptome")
    assert not output.exists()
    CONVERT.convert(source, output, ref_type="transcriptome", strand="+")
    with h5py.File(output) as store:
        assert store["reads/000000000000"].attrs["ref_name"] == "stat"


def test_report_counts_gapped_contexts_and_retains_partial_reads(tmp_path):
    source, output = tmp_path / "directrm.h5", tmp_path / "converted/split0.h5"
    with h5py.File(source, "w") as store:
        group = add_read(store, windows=20)
        group["start"][10:] = group["start"][10:] + 100
        add_read(store, read_id="partial-read", windows=6)
    report = CONVERT.convert(source, output, chunk_size=3)
    assert report["read_count"] == 2 and report["feature_rows"] == 26
    assert report["prepared_candidates"] == 4
    assert report["reads_without_complete_context"] == 1
    csv, prepared = tmp_path / "step6.csv", tmp_path / "prepared.csv"
    MERGE.merge(output.parent, csv)
    assert nanoremix_main(["prepare", "--input", str(csv), "--chemistry", "RNA004",
                           "--format", "step6", "--output", str(prepared)]) == 0
    assert len(pd.read_csv(prepared)) == report["prepared_candidates"]


def test_negative_reads_require_explicit_exclusion_and_fail_atomically(tmp_path):
    source, output = tmp_path / "directrm.h5", tmp_path / "split0.h5"
    with h5py.File(source, "w") as store:
        add_read(store, reference="a:+")
        add_read(store, reference="z:-", read_id="read-two")
    with pytest.raises(ValueError, match="--positive-only"):
        CONVERT.convert(source, output)
    assert not output.exists() and list(tmp_path.glob("*.tmp")) == []
    report = CONVERT.convert(source, output, positive_only=True)
    assert report["read_count"] == 1 and report["skipped_negative_reads"] == 1


def test_stride_five_cannot_supply_model_context(tmp_path):
    source, output = tmp_path / "directrm.h5", tmp_path / "split0.h5"
    with h5py.File(source, "w") as store:
        add_read(store, step=5)
    with pytest.raises(ValueError, match="--step 1"):
        CONVERT.convert(source, output, chunk_size=2)
    assert not output.exists()


@pytest.mark.parametrize("damage, message", [
    ("nonfinite", "signal statistics"), ("duplicate", "strictly increasing"),
    ("onehot", "one-hot"), ("missing", "Missing DirectRM dataset"),
    ("kmer", "shape"), ("float_start", "integer start"),
])
def test_rejects_corrupt_feature_contracts(tmp_path, damage, message):
    source, output = tmp_path / "directrm.h5", tmp_path / "split0.h5"
    with h5py.File(source, "w") as store:
        group = add_read(store)
        if damage == "nonfinite":
            group["stat"][5, 0, 0] = np.nan
        elif damage == "duplicate":
            group["start"][5] = group["start"][4]
        elif damage == "onehot":
            group["seq"][5, 0, :] = 0
        elif damage == "missing":
            del group["stat"]
        elif damage == "kmer":
            del group["seq"]
            group.create_dataset("seq", data=np.zeros((9, 5, 4)))
        else:
            del group["start"]
            group.create_dataset("start", data=np.arange(9, dtype=float) + 100)
    with pytest.raises(ValueError, match=message):
        CONVERT.convert(source, output, chunk_size=2)
    assert not output.exists() and list(tmp_path.glob("*.tmp")) == []


def test_existing_output_is_preserved(tmp_path):
    output = tmp_path / "split0.h5"
    output.write_bytes(b"existing result")
    with pytest.raises(FileExistsError, match="overwrite"):
        CONVERT.convert(tmp_path / "does-not-exist.h5", output)
    assert output.read_bytes() == b"existing result"


def test_standalone_command(tmp_path):
    source, output = tmp_path / "directrm.h5", tmp_path / "split0.h5"
    with h5py.File(source, "w") as store:
        add_read(store)
    result = subprocess.run([sys.executable, str(ROOT / "tools/convert_directrm_hdf5.py"),
                             "--input", str(source), "--output", str(output), "--chunk-size", "2"],
                            cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert '"prepared_candidates": 1' in result.stdout
    assert list(MERGE.hdf5_batches(output, 10))[0][0].iloc[0].read_id == "read-one"
