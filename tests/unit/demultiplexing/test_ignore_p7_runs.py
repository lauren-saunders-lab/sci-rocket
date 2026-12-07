import gzip
import logging
import pathlib
import sys

import pandas as pd
import pytest

SCRIPTS = pathlib.Path(__file__).resolve().parents[3] / "workflow" / "scripts" / "demultiplexing"
sys.path.insert(0, str(SCRIPTS))

import demux_rocket  # noqa: E402

BARCODES = SCRIPTS.parents[1] / "examples" / "example_barcodes.tsv"

RUN_FORCED = "260916_VH01934_319_AAF5G3YHV"
FC_FORCED = "AAF5G3YHV"
FC_MATCHED = "AAF5HVVHV"


def rc(seq):
    return seq[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def barcode(barcodes, kind, name):
    return barcodes.query("type == @kind and barcode == @name")["sequence"].iloc[0]


def make_read_pair(barcodes, idx, flowcell, i7, p5_well, rt_well="P01-A01", lig="LIG1"):
    name = f"VH01934:1:{flowcell}:1:1101:{idx}:1000"
    i5 = rc(barcode(barcodes, "p5", p5_well))
    r1 = barcode(barcodes, "ligation", lig) + "CAGAGC" + "ACGTACGT" + barcode(barcodes, "rt", rt_well)
    r2 = "GATTACA" * 12
    comment = f"1:N:0:{i7}+{i5}"
    return (
        f"@{name} {comment}\n{r1}\n+\n{'F' * len(r1)}\n",
        f"@{name} {comment.replace('1:N', '2:N', 1)}\n{r2}\n+\n{'F' * len(r2)}\n",
    )


def count_reads(path):
    with gzip.open(path, "rt") as fh:
        return sum(1 for _ in fh) // 4


@pytest.fixture
def setup(tmp_path):
    barcodes = pd.read_csv(BARCODES, sep="\t", dtype=str)
    samples = pd.DataFrame(
        [
            # B01 library on p5 A02; B02 library on p5 A01 (both RT P01-A01).
            {"experiment_name": "exp", "p5": "A02", "p7": "B01", "rt": "P01-A01", "sample_name": "libB01", "species": "x", "n_expected_cells": "1"},
            {"experiment_name": "exp", "p5": "A01", "p7": "B02", "rt": "P01-A01", "sample_name": "libB02", "species": "x", "n_expected_cells": "1"},
        ]
    )
    b01 = barcode(barcodes, "p7", "B01")
    b02 = barcode(barcodes, "p7", "B02")
    reads = [
        # Forced run: heavily-N i7 is assigned B01 -> libB01.
        make_read_pair(barcodes, 1, FC_FORCED, "NCCNNCNNAN", "A02"),
        # Forced run: even a B02-looking i7 is assigned B01, and B01 x A01 is not a sample -> discarded.
        make_read_pair(barcodes, 2, FC_FORCED, b02, "A01"),
        # Non-forced run: same heavily-N i7 cannot be matched -> discarded.
        make_read_pair(barcodes, 3, FC_MATCHED, "NCCNNCNNAN", "A02"),
        # Non-forced run: i7 matched normally.
        make_read_pair(barcodes, 4, FC_MATCHED, b02, "A01"),
        make_read_pair(barcodes, 5, FC_MATCHED, b01, "A02"),
    ]
    r1, r2 = tmp_path / "R1.fastq.gz", tmp_path / "R2.fastq.gz"
    with gzip.open(r1, "wt") as f1, gzip.open(r2, "wt") as f2:
        for a, b in reads:
            f1.write(a)
            f2.write(b)
    return barcodes, samples, r1, r2, tmp_path / "out"


def test_ignore_p7_runs_end_to_end(setup):
    barcodes, samples, r1, r2, out = setup
    out.mkdir()
    demux_rocket.sciseq_sample_demultiplexing(
        log=logging.getLogger("test"),
        experiment_name="exp",
        samples=samples,
        barcodes=barcodes,
        path_r1=str(r1),
        path_r2=str(r2),
        path_out=str(out),
        ignore_p7_runs={RUN_FORCED: "B01"},
    )
    assert count_reads(out / "libB01_R1.fastq.gz") == 2  # reads 1 and 5
    assert count_reads(out / "libB02_R1.fastq.gz") == 1  # read 4
    assert count_reads(out / "exp_R1_discarded.fastq.gz") == 2  # reads 2 and 3


def test_ignore_p7_runs_rejects_unconfigured_well(setup):
    barcodes, samples, r1, r2, out = setup
    out.mkdir()
    with pytest.raises(SystemExit):
        demux_rocket.sciseq_sample_demultiplexing(
            log=logging.getLogger("test"),
            experiment_name="exp",
            samples=samples,
            barcodes=barcodes,
            path_r1=str(r1),
            path_r2=str(r2),
            path_out=str(out),
            ignore_p7_runs={RUN_FORCED: "C05"},
        )


def test_parse_ignore_p7_runs():
    assert demux_rocket.parse_ignore_p7_runs("") == {}
    assert demux_rocket.parse_ignore_p7_runs(f"/mnt/x/{RUN_FORCED}/=B01, RUN2=B02") == {RUN_FORCED: "B01", "RUN2": "B02"}
    with pytest.raises(ValueError):
        demux_rocket.parse_ignore_p7_runs("no_well_given")


def test_lookup_forced_p7_handles_flowcell_side_prefix():
    runs = {"AHXYZ": ("SEQ", "B01", "run")}
    assert demux_rocket.lookup_forced_p7("A00:1:HXYZ:1:1:1:1", runs, {}) == ("SEQ", "B01", "run")
    assert demux_rocket.lookup_forced_p7("A00:1:OTHER:1:1:1:1", runs, {}) is None
    assert demux_rocket.lookup_forced_p7("noColons", runs, {}) is None
