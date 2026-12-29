"""Exercise raw-feature contracts with simulated Remora reads and real HDF5 I/O."""

from collections import Counter
import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from nanoremix.cli import main


pytest.importorskip("tqdm")
ROOT = Path(__file__).resolve().parents[1]


def load_script(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


EXTRACT = load_script("rna004_extract", "upstream_reference/RNA004/preprocess_pipeline/feature_extraction_rna004.py")
MERGE = load_script("rna004_merge", "upstream_reference/RNA004/preprocess_human_pipeline/merge_step6.py")


def make_read(read_id="read/one", strand="+", length=600):
    rng = np.random.default_rng(25)
    sequence = "".join(rng.choice(list("ACGT"), length))
    metrics = {
        name: (np.arange(length, dtype=np.float32) / 10 + index)
        for index, name in enumerate(EXTRACT.STAT_COLUMNS)
    }

    def compute(metric=None, **kwargs):
        names = ("mean", "sd", "dwell") if metric == "dwell_mean_sd" else ("min", "q1", "median", "q3", "max")
        return {name: metrics[name].copy() for name in names}

    return SimpleNamespace(
        read_id=read_id, ref_seq=sequence, seq=sequence, seq_len=length,
        cigar=[(0, length)], full_align={"qual": "I" * length},
        ref_reg=SimpleNamespace(ctg="ref/α", strand=strand, start=100, end=100 + length),
        compute_per_base_metric=compute, set_refine_signal_mapping=lambda *args, **kwargs: None,
    )


@pytest.fixture
def runtime(tmp_path, monkeypatch):
    reads = {"read/one": make_read(), "read-two": make_read("read-two")}
    pod5_path = tmp_path / "pod5/split0/reads.pod5"
    pod5_path.parent.mkdir(parents=True)
    pod5_path.touch()
    bam_path = tmp_path / "bam/split0_sorted.bam"
    bam_path.parent.mkdir()
    bam_path.touch()
    Path(str(bam_path) + ".bai").touch()

    class Dataset:
        def __init__(self, path):
            self.read_ids = list(reads)

        def get_read(self, read_id):
            return reads[read_id]

        def __enter__(self):
            return self

        def __exit__(self, *args):
            pass

    class Bam:
        def __init__(self, path):
            pass

        def fetch(self, **kwargs):
            return [SimpleNamespace(query_name=name) for name in reads]

        def get_first_alignment(self, name):
            return name

    monkeypatch.setattr(EXTRACT, "pod5", SimpleNamespace(DatasetReader=Dataset), raising=False)
    monkeypatch.setattr(EXTRACT, "io", SimpleNamespace(
        RefRegion=lambda **kwargs: SimpleNamespace(**kwargs), ReadIndexedBam=Bam,
        Read=SimpleNamespace(from_pod5_and_alignment=lambda read, alignment: read),
    ), raising=False)
    monkeypatch.setattr(EXTRACT, "util", SimpleNamespace(seq_to_int=lambda sequence: sequence), raising=False)
    monkeypatch.setattr(EXTRACT, "sig_map_refiner", SimpleNamespace(
        extract_levels=lambda sequence: np.arange(len(sequence), dtype=np.float32)
    ), raising=False)
    monkeypatch.setattr(EXTRACT, "candidate_starts", {
        ("ref/α", "+"): np.arange(100, 109), ("ref/α", "-"): np.arange(100, 109),
    }, raising=False)
    monkeypatch.setattr(EXTRACT, "regions", pd.DataFrame([
        {"seqnames": "ref/α", "start": 100, "end": 109, "strand": "+"},
    ]), raising=False)
    monkeypatch.setattr(EXTRACT, "FLAGS", SimpleNamespace(
        pod5_dir=str(tmp_path / "pod5"), bam=str(tmp_path / "bam"),
        output=str(tmp_path / "features"), output_format="npz", kmer=9,
        step=1, resquiggle=True, read_ids=None, run_id="test",
    ), raising=False)
    return reads


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("step", [1, 3])
def test_vector_windows_keep_statistics_and_sequence_in_target_orientation(runtime, strand, step):
    read = make_read(strand=strand)
    EXTRACT.FLAGS.step = step
    values = EXTRACT.extract_kmer_features(read)
    sequence = EXTRACT.one_hot_encoding(read.ref_seq)
    stats = EXTRACT.extract_signal_stats(read)
    levels = EXTRACT.sig_map_refiner.extract_levels(read.ref_seq)
    for index, position in enumerate(range(100, 109, step)):
        offset = position - 100
        for observed, original in zip(values[:3], (sequence, stats, levels)):
            expected = original[offset:offset + 9] if strand == "+" else original[::-1][offset:offset + 9][::-1]
            np.testing.assert_array_equal(observed[index], expected)
        assert values[4][index] == [read.read_id, "ref/α", position, position + 9, 9, strand]


def test_vector_windows_retain_last_complete_window_and_drop_nan_windows(runtime):
    read = make_read(length=17)
    seq, stat, level, bse, coords = EXTRACT.extract_kmer_features(read)
    assert len(coords) == 9 and coords[-1][2:4] == [108, 117]
    original = read.compute_per_base_metric

    def with_nan(metric=None, **kwargs):
        values = original(metric, **kwargs)
        if "mean" in values:
            values["mean"][0] = np.nan
        return values

    read.compute_per_base_metric = with_nan
    filtered = EXTRACT.extract_kmer_features(read)
    assert [coord[2] for coord in filtered[4]] == list(range(101, 109))
    for before, after in zip((seq, stat, level, bse), filtered[:4]):
        np.testing.assert_array_equal(after, before[1:])


def test_npz_hdf5_merge_and_prepare_produce_the_same_model_input(runtime, tmp_path):
    h5py = pytest.importorskip("h5py")
    for output_format in ("npz", "hdf5"):
        EXTRACT.FLAGS.output_format = output_format
        EXTRACT.FLAGS.output = str(tmp_path / output_format)
        EXTRACT.iterate_split("split0")
        assert MERGE.merge(tmp_path / output_format, tmp_path / f"{output_format}.csv", chunk_size=2) == 18
        assert main(["prepare", "--input", str(tmp_path / f"{output_format}.csv"),
                     "--output", str(tmp_path / f"{output_format}-prepared.csv"),
                     "--chemistry", "RNA004", "--format", "step6"]) == 0
    with np.load(tmp_path / "npz/split0.npz", allow_pickle=False) as old, h5py.File(tmp_path / "hdf5/split0.h5") as new:
        assert new.attrs["complete"]
        assert new.attrs["feature_rows"] == 18
        assert new.attrs["read_count"] == 2
        for key in ("seq", "stat", "level", "bse"):
            actual = np.concatenate([new["reads"][read][key][:] for read in sorted(new["reads"])])
            np.testing.assert_array_equal(actual, old[key])
        assert {group.attrs["read_id"] for group in new["reads"].values()} == set(runtime)
    for suffix in (".csv", "-prepared.csv"):
        a = pd.read_csv(tmp_path / ("npz" + suffix))
        b = pd.read_csv(tmp_path / ("hdf5" + suffix))
        pd.testing.assert_frame_equal(a, b)
    prepared = pd.read_csv(tmp_path / "hdf5-prepared.csv")
    assert len(prepared) == 2
    for _, row in prepared.iterrows():
        assert row["9mer_final"].replace("_", "").replace("U", "T") == runtime[row.read_id].ref_seq[:17]


def test_streaming_writer_receives_each_read_before_the_next_is_extracted(runtime, tmp_path, monkeypatch):
    pytest.importorskip("h5py")
    events = []
    original_extract = EXTRACT.extract_kmer_features
    original_write = EXTRACT.write_hdf5_read

    def extract(read):
        events.append(("extract", read.read_id))
        return original_extract(read)

    def write(group, number, values):
        events.append(("write", values[4][0][0]))
        return original_write(group, number, values)

    monkeypatch.setattr(EXTRACT, "extract_kmer_features", extract)
    monkeypatch.setattr(EXTRACT, "write_hdf5_read", write)
    EXTRACT.FLAGS.output_format = "hdf5"
    EXTRACT.iterate_split("split0")
    assert [event[0] for event in events] == ["extract", "write", "extract", "write"]


def test_short_reads_and_explicit_read_selection_are_preserved(runtime, tmp_path):
    h5py = pytest.importorskip("h5py")
    runtime["short"] = make_read("short", length=500)
    EXTRACT.FLAGS.output_format = "hdf5"
    EXTRACT.FLAGS.read_ids = {"short", "read-two"}
    EXTRACT.iterate_split("split0")
    with h5py.File(tmp_path / "features/split0.h5") as store:
        assert store.attrs["read_count"] == 1
        assert store["reads/000000000000"].attrs["read_id"] == "read-two"
        assert json.loads(store.attrs["read_counts"])["short_read"] == 1


def test_single_pod5_file_layout_is_supported(tmp_path):
    path = tmp_path / "split0.pod5"
    path.touch()
    assert EXTRACT.find_pod5_files(tmp_path, "split0") == [path]


@pytest.mark.parametrize("failure", ["empty", "write"])
def test_failed_streaming_does_not_publish_partial_files(runtime, tmp_path, monkeypatch, failure):
    pytest.importorskip("h5py")
    EXTRACT.FLAGS.output_format = "hdf5"
    if failure == "empty":
        EXTRACT.FLAGS.read_ids = set()
        error, message = RuntimeError, "zero rows"
    else:
        def fail(*args):
            raise OSError("simulated disk failure")
        monkeypatch.setattr(EXTRACT, "write_hdf5_read", fail)
        error, message = OSError, "disk failure"
    with pytest.raises(error, match=message):
        EXTRACT.iterate_split("split0")
    assert not list((tmp_path / "features").iterdir())


@pytest.mark.parametrize("corruption", ["schema", "complete", "count", "columns", "seq", "nan", "negative", "strand", "start"])
def test_corrupt_hdf5_is_rejected_without_step6_output(runtime, tmp_path, corruption):
    h5py = pytest.importorskip("h5py")
    EXTRACT.FLAGS.output_format = "hdf5"
    EXTRACT.iterate_split("split0")
    with h5py.File(tmp_path / "features/split0.h5", "r+") as store:
        group = store["reads/000000000000"]
        if corruption == "schema":
            store.attrs["schema"] = "unknown"
        elif corruption == "complete":
            store.attrs["complete"] = False
        elif corruption == "count":
            store.attrs["feature_rows"] = 123
        elif corruption == "columns":
            store.attrs["stat_columns"] = json.dumps(EXTRACT.STAT_COLUMNS[::-1])
        elif corruption == "seq":
            group["seq"][0, 0] = [0, 0, 0, 0]
        elif corruption == "nan":
            group["stat"][0, 0, 0] = np.nan
        elif corruption == "negative":
            group["stat"][0, 0, 2] = -1
        elif corruption == "strand":
            group.attrs["strand"] = "unknown"
        else:
            group["start"][0] = -1
    with pytest.raises(ValueError):
        MERGE.merge(tmp_path / "features", tmp_path / "step6.csv", chunk_size=2)
    assert not (tmp_path / "step6.csv").exists()
    assert not list(tmp_path.glob(".step6.csv.*.tmp"))


def test_legacy_npz_numeric_coordinate_headers_are_supported(runtime, tmp_path):
    EXTRACT.iterate_split("split0")
    path = tmp_path / "features/split0.csv"
    frame = pd.read_csv(path)
    frame.columns = range(6)
    frame.to_csv(path, index=False)
    assert MERGE.merge(path.parent, tmp_path / "step6.csv") == 18


def test_npz_coordinate_columns_are_matched_by_name(runtime, tmp_path):
    EXTRACT.iterate_split("split0")
    path = tmp_path / "features/split0.csv"
    frame = pd.read_csv(path)
    frame[frame.columns[::-1]].to_csv(path, index=False)
    MERGE.merge(path.parent, tmp_path / "step6.csv")
    output = pd.read_csv(tmp_path / "step6.csv")
    assert output.ref_start.min() == 100 and output.ref_name.eq("ref/α").all()


def test_duplicate_split_formats_are_rejected(runtime, tmp_path):
    EXTRACT.iterate_split("split0")
    (tmp_path / "features/split0.h5").touch()
    with pytest.raises(ValueError, match="same split"):
        MERGE.merge(tmp_path / "features", tmp_path / "step6.csv")


def test_existing_features_and_step6_are_not_overwritten(runtime, tmp_path):
    EXTRACT.iterate_split("split0")
    original = (tmp_path / "features/split0.npz").read_bytes()
    with pytest.raises(FileExistsError):
        EXTRACT.iterate_split("split0")
    assert (tmp_path / "features/split0.npz").read_bytes() == original
    output = tmp_path / "step6.csv"
    output.write_text("existing result", encoding="utf-8")
    with pytest.raises(FileExistsError):
        MERGE.merge(tmp_path / "features", output)
    assert output.read_text(encoding="utf-8") == "existing result"


def test_hdf5_preserves_negative_strand_and_prepare_still_rejects_it(runtime, tmp_path):
    pytest.importorskip("h5py")
    for name in runtime:
        runtime[name] = make_read(name, strand="-")
    EXTRACT.FLAGS.output_format = "hdf5"
    EXTRACT.iterate_split("split0")
    output = tmp_path / "step6.csv"
    MERGE.merge(tmp_path / "features", output)
    assert pd.read_csv(output).strand.eq("-").all()
    prepared = tmp_path / "prepared.csv"
    assert main(["prepare", "--input", str(output), "--output", str(prepared),
                 "--chemistry", "RNA004", "--format", "step6"]) == 2
    assert not prepared.exists()


def test_legacy_npz_row_mismatch_aborts_without_output(runtime, tmp_path):
    EXTRACT.iterate_split("split0")
    path = tmp_path / "features/split0.csv"
    pd.read_csv(path).iloc[:-1].to_csv(path, index=False)
    with pytest.raises(ValueError, match="Row mismatch"):
        MERGE.merge(path.parent, tmp_path / "step6.csv")
    assert not (tmp_path / "step6.csv").exists()
