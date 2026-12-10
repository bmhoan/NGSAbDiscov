from collections import Counter

import pytest
from Bio.Seq import Seq

from pipeline.amplicon_extract import extract_between_primers, summarize_inserts


UPSTREAM = "GGTACAATTGGATAAAAGAGAGGCTGCTAGC"
DOWNSTREAM = "GACTACAAAGACCACGACGG"


def test_extract_between_primers_handles_both_read_orientations():
    insert = "GCTTGG"
    amplicon = f"AAA{UPSTREAM}{insert}{DOWNSTREAM}TTT"

    assert extract_between_primers(amplicon, UPSTREAM, DOWNSTREAM) == (
        insert,
        "forward",
    )
    assert extract_between_primers(
        str(Seq(amplicon).reverse_complement()),
        UPSTREAM,
        DOWNSTREAM,
    ) == (insert, "reverse")


def test_summarize_inserts_reports_amino_acid_counts_and_frequencies():
    nt_table, aa_table, qc = summarize_inserts(
        Counter({"GCTTGG": 3, "GCTTGA": 1, "GCTA": 2}),
        total_merged_reads=10,
    )

    assert nt_table["count"].sum() == 6
    assert aa_table.loc[aa_table["sequence_aa"] == "AW", "count"].item() == 3
    assert aa_table.loc[aa_table["sequence_aa"] == "A*", "count"].item() == 1
    assert aa_table["frequency"].sum() == pytest.approx(1.0)
    assert qc["primer_bounded_reads"] == 6
    assert qc["in_frame_reads"] == 4
    assert qc["stop_free_reads"] == 3
