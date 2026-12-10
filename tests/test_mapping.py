import csv
import io

import pytest

from metadata_servers.bowtie.assemblies import resolve_assembly
from metadata_servers.bowtie.mapping import (
    Hit,
    alias_map,
    build_rows,
    contig_key,
    lift_hit,
    parse_bowtie_output,
    parse_sequences,
    reverse_complement,
    to_csv,
)

SEQ = "GACCGGAACGATCTCGCGTA"


def test_parse_sequences():
    assert parse_sequences("acgu, TTT\r\n\nGGG,") == ["ACGT", "TTT", "GGG"]
    assert parse_sequences(["AAA", "CCC"]) == ["AAA", "CCC"]


def test_resolve_assembly():
    assert resolve_assembly("human").name == "GRCh38"
    assert resolve_assembly("Mouse", "mm10").name == "GRCm38"
    assert resolve_assembly("human", "grch37").name == "GRCh37"
    with pytest.raises(ValueError, match="assembly"):
        resolve_assembly("human", "mm10")
    with pytest.raises(ValueError, match="organism"):
        resolve_assembly("rat")


def test_parse_bowtie_output():
    # Captured verbatim from bowtie 1.3.1 on a synthetic genome: offsets are
    # 0-based, a hit with no mismatches ends in an empty field, and the
    # reference name is truncated at the first whitespace.
    text = (
        "0\t+\tchr1\t300\tGACCGGAACGATCTCGCGTA\tIIIIIIIIIIIIIIIIIIII\t1\t\n"
        "0\t-\tchr1\t690\tTACGCGAGATCGTTCCGGTC\tIIIIIIIIIIIIIIIIIIII\t0\t\n"
        "1\t+\tchr2\t320\tGGCACTGCGGCTGGAGGTGG\tIIIIIIIIIIIIIIIIIIII\t0\t7:A>C\n"
    )
    assert parse_bowtie_output(text) == {
        0: [Hit("chr1", 300, 320, "+", 0), Hit("chr1", 690, 710, "-", 0)],
        1: [Hit("chr2", 320, 340, "+", 1)],
    }
    assert parse_bowtie_output("") == {}


def test_parse_bowtie_output_counts_multiple_mismatches():
    text = "0\t-\tchr2\t5\t" + SEQ + "\t" + "I" * 20 + "\t0\t3:A>G,7:C>T\n"
    assert parse_bowtie_output(text) == {0: [Hit("chr2", 5, 25, "-", 2)]}


def lifter(offset, strand="+", size=1000):
    def convert(chrom, pos):
        new = pos + offset
        return [(chrom, new if strand == "+" else size - 1 - new, strand, 1)]

    return convert


def test_lift_same_strand():
    hit = Hit("chr1", 100, 120, "+", 0)
    status, lifted = lift_hit(hit, SEQ, lifter(50), lambda *_: SEQ)
    assert (status, lifted) == ("lifted", Hit("chr1", 150, 170, "+", 0))


def test_lift_inverted_segment_flips_strand():
    hit = Hit("chr1", 100, 120, "+", 0)
    status, lifted = lift_hit(
        hit, SEQ, lifter(0, "-"), lambda *_: reverse_complement(SEQ)
    )
    assert (status, lifted) == ("lifted", Hit("chr1", 880, 900, "-", 0))


def test_lift_detects_changed_sequence():
    hit = Hit("chr1", 100, 120, "+", 0)
    status, lifted = lift_hit(hit, SEQ, lifter(0), lambda *_: "T" + SEQ[1:])
    assert status == "sequence_changed"
    assert lifted is not None


def test_lift_fails_when_unmapped_or_span_changes():
    hit = Hit("chr1", 100, 120, "+", 0)
    assert lift_hit(hit, SEQ, lambda *_: [], lambda *_: SEQ) == ("failed", None)
    indel = lambda c, p: [(c, p + (3 if p > 110 else 0), "+", 1)]
    assert lift_hit(hit, SEQ, indel, lambda *_: SEQ) == ("failed", None)


def test_lift_reports_a_contig_the_chain_does_not_cover():
    # pyliftover returns None for an unknown contig and [] for a position it
    # cannot place, which are worth telling apart.
    hit = Hit("GL000192.1", 100, 120, "+", 0)
    assert lift_hit(hit, SEQ, lambda *_: None, lambda *_: SEQ) == ("no_chain", None)


def test_contig_key_matches_gencode_and_ucsc_spellings():
    assert contig_key("GL000192.1") == "gl000192"
    assert contig_key("chr1_gl000192_random") == "gl000192"
    assert contig_key("chrUn_GL000195v1") == "gl000195"
    assert contig_key("KI270706.1") == contig_key("chr1_KI270706v1_random")
    assert contig_key("chr1") is None and contig_key("chrM") is None


def test_alias_map_only_covers_names_that_differ():
    assert alias_map(
        ["chr1", "GL000192.1", "GL000999.1"],
        ["chr1", "chr1_gl000192_random", "chrUn_gl000221"],
    ) == {"GL000192.1": "chr1_gl000192_random"}


def test_trimmed_queries_report_what_was_aligned():
    rows = build_rows(
        ["G" + SEQ, SEQ],
        {0: [Hit("chr1", 50, 70, "+", 0)]},
        "GRCh38",
        "GRCh38",
        10,
        None,
        trimmed={0},
    )
    assert (rows[0].status, rows[0].aligned_sequence) == ("mapped_trimmed", SEQ)
    assert rows[0].sequence == "G" + SEQ
    assert (rows[1].status, rows[1].aligned_sequence) == ("unmapped", SEQ)


def test_lift_checks_the_trimmed_sequence_for_a_trimmed_query():
    # The genome carries only the 20-mer, not the appended G in front of it.
    rows = build_rows(
        ["G" + SEQ],
        {0: [Hit("chr1", 100, 120, "+", 0)]},
        "GRCh37",
        "GRCh38",
        10,
        lambda hit, sequence: lift_hit(hit, sequence, lifter(0), lambda *_: SEQ),
        trimmed={0},
    )
    assert rows[0].liftover_status == "lifted"


def test_every_query_gets_a_row():
    many = [Hit("chr1", i, i + 20, "+", 0) for i in range(3)]
    rows = build_rows([SEQ, "A" * 20, "NOTDNA"], {0: many}, "GRCh38", "GRCh38", 2, None)
    assert [(r.query_id, r.status) for r in rows] == [
        (0, "mapped"),
        (0, "mapped"),
        (1, "unmapped"),
        (2, "invalid"),
    ]
    assert rows[0].truncated and rows[0].n_hits == 2
    parsed = list(csv.DictReader(io.StringIO(to_csv(rows))))
    assert (parsed[0]["start"], parsed[0]["end"]) == ("1", "20")
    assert parsed[0]["latest_start"] == "1"
    assert parsed[2]["start"] == ""
