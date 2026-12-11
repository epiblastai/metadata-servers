import csv
import io

from metadata_servers.bowtie.annotation import (
    Feature,
    annotate,
    read_gtf,
    to_lines,
    tss_distance,
)
from metadata_servers.bowtie.mapping import Hit, build_rows, to_csv

SEQ = "GACCGGAACGATCTCGCGTA"


def gtf_line(kind, start, end, strand, gene, extra=""):
    attrs = f'gene_id "{gene}.7"; gene_type "protein_coding"; gene_name "{gene}"; '
    return f"chr1\tHAVANA\t{kind}\t{start}\t{end}\t.\t{strand}\t.\t{attrs}{extra}\n"


CANONICAL = 'tag "basic"; tag "Ensembl_canonical";'

# FWD: a + strand gene whose canonical transcript has two exons, plus a longer
# alternative transcript that starts earlier. REV: a - strand gene upstream of
# it, so the two share a bidirectional promoter. Coordinates are 1-based.
GTF = [
    "##provider: GENCODE\n",
    gtf_line("gene", 4001, 9000, "+", "FWD"),
    gtf_line("transcript", 5001, 9000, "+", "FWD", CANONICAL),
    gtf_line("exon", 5001, 5200, "+", "FWD", "exon_number 1; " + CANONICAL),
    gtf_line("CDS", 5101, 5200, "+", "FWD", "exon_number 1; " + CANONICAL),
    gtf_line("exon", 6001, 6300, "+", "FWD", "exon_number 2; " + CANONICAL),
    gtf_line("CDS", 6001, 6100, "+", "FWD", "exon_number 2; " + CANONICAL),
    gtf_line("UTR", 6101, 6300, "+", "FWD", CANONICAL),
    gtf_line("transcript", 4001, 6300, "+", "FWD"),
    gtf_line("exon", 4001, 4100, "+", "FWD", "exon_number 1;"),
    gtf_line("exon", 6001, 6300, "+", "FWD", "exon_number 2;"),
    gtf_line("gene", 3001, 4800, "-", "REV"),
    gtf_line("transcript", 3001, 4800, "-", "REV", CANONICAL),
    gtf_line("exon", 3001, 4800, "-", "REV", "exon_number 1; " + CANONICAL),
]


def lookups(gtf=GTF):
    def lookup(table):
        def overlapping(chrom, start, end):
            return [
                f for f in table if f.chrom == chrom and f.start < end and f.end > start
            ]

        return overlapping

    features, tss = read_gtf(gtf)
    return lookup(features), lookup(tss)


def test_read_gtf_builds_sorted_deduplicated_tables():
    features, tss = read_gtf(GTF)
    assert features == sorted(features, key=lambda f: (f.chrom, f.start, f.end))
    # The exon shared by both transcripts appears once, numbered by the
    # canonical one whichever transcript comes first in the file.
    shared = [f for f in features if (f.kind, f.start) == ("exon", 6000)]
    assert [f.exon_number for f in shared] == ["2"]
    assert read_gtf(GTF[:1] + GTF[8:] + GTF[1:8])[0] == features
    alternative = [f for f in features if (f.kind, f.start) == ("exon", 4000)]
    assert [f.exon_number for f in alternative] == [""]
    assert all(f.kind != "UTR" for f in features)
    # Versions are dropped from gene ids, and only canonical starts are kept:
    # the last base of a - strand transcript, the first of a + strand one.
    assert [(f.gene_id, f.start, f.end) for f in tss] == [
        ("REV", 4799, 4800),
        ("FWD", 5000, 5001),
    ]


def test_genes_without_a_canonical_transcript_keep_every_start():
    plain = [line.replace(' tag "Ensembl_canonical";', "") for line in GTF]
    _, tss = read_gtf(plain)
    assert [f.start for f in tss if f.gene_id == "FWD"] == [4000, 5000]


def test_features_round_trip_through_their_table_lines():
    features, tss = read_gtf(GTF)
    for table in (features, tss):
        lines = list(to_lines(table))
        parsed = [Feature.from_fields(line.rstrip("\n").split("\t")) for line in lines]
        assert parsed == table


def test_tss_distance_is_signed_by_the_direction_of_transcription():
    forward = Feature("chr1", 100, 101, "+", "tss", "G", "G", "t")
    reverse = Feature("chr1", 100, 101, "-", "tss", "G", "G", "t")
    assert tss_distance(forward, 70, 90) == -11  # last base 89, upstream
    assert tss_distance(forward, 101, 121) == 1
    assert tss_distance(forward, 90, 110) == 0
    assert tss_distance(forward, 100, 120) == 0
    assert tss_distance(reverse, 70, 90) == 11
    assert tss_distance(reverse, 101, 121) == -1


def test_annotate_classifies_the_hit_within_each_gene():
    features, tss = lookups()
    coding = annotate("chr1", 5150, 5170, features, tss)
    assert coding.gene_names == ["FWD"]
    assert coding.gene_ids == ["FWD"]
    assert coding.gene_types == ["protein_coding"]
    assert (coding.gene_features, coding.canonical_exons) == (["CDS"], ["1"])
    utr = annotate("chr1", 6200, 6220, features, tss)
    assert (utr.gene_features, utr.canonical_exons) == (["exon"], ["2"])
    intron = annotate("chr1", 5500, 5520, features, tss)
    assert (intron.gene_features, intron.canonical_exons) == (["intron"], [""])
    # Exonic only in the alternative transcript, where the genes also overlap.
    both = annotate("chr1", 4050, 4070, features, tss)
    assert both.gene_names == ["REV", "FWD"]
    assert both.gene_features == ["exon", "exon"]
    assert both.canonical_exons == ["1", ""]


def test_annotate_finds_promoters_on_both_strands():
    features, tss = lookups()
    # Between the two start sites (REV at 4799, FWD at 5000), nearer to REV.
    found = annotate("chr1", 4850, 4870, features, tss)
    assert found.promoter_gene_names == ["REV", "FWD"]
    assert (found.nearest_tss_gene_name, found.nearest_tss_distance) == ("REV", -51)
    # 400 bases downstream of FWD's start, and 600 upstream of REV's.
    inside = annotate("chr1", 5400, 5420, features, tss)
    assert inside.promoter_gene_names == ["FWD", "REV"]
    assert inside.nearest_tss_distance == 400
    # 700 bases downstream of FWD's start is outside its promoter.
    past = annotate("chr1", 5700, 5720, features, tss)
    assert past.promoter_gene_names == ["REV"]
    assert (past.nearest_tss_gene_name, past.nearest_tss_distance) == ("FWD", 700)


def test_annotate_widens_the_search_for_the_nearest_tss():
    features, tss = lookups()
    far = annotate("chr1", 60_000, 60_020, features, tss)
    assert far.gene_ids == [] and far.promoter_gene_ids == []
    assert (far.nearest_tss_gene_name, far.nearest_tss_distance) == ("FWD", 55_000)
    nowhere = annotate("chr9", 100, 120, features, tss)
    assert nowhere.nearest_tss_gene_id == ""
    assert nowhere.nearest_tss_distance is None


def test_rows_carry_the_annotation_of_the_latest_position():
    features, tss = lookups()
    seen = []

    def annotate_hit(hit):
        seen.append(hit)
        return annotate(hit.chrom, hit.start, hit.end, features, tss)

    def lift(hit, sequence):
        if hit.start == 0:
            return "failed", None
        return "lifted", Hit(hit.chrom, hit.start + 4000, hit.end + 4000, "+", 0)

    hits = {0: [Hit("chr1", 50, 70, "+", 0)], 1: [Hit("chr1", 0, 20, "+", 0)]}
    rows = build_rows(
        [SEQ, SEQ, "A" * 20], hits, "GRCh37", "GRCh38", 10, lift, annotate=annotate_hit
    )
    assert seen == [Hit("chr1", 4050, 4070, "+", 0)]
    parsed = list(csv.DictReader(io.StringIO(to_csv(rows))))
    assert parsed[0]["gene_names"] == "REV;FWD"
    assert parsed[0]["gene_features"] == "exon;exon"
    assert parsed[0]["canonical_exons"] == "1;"
    # 930 bases upstream of FWD's start, but too far downstream of REV's.
    assert parsed[0]["promoter_gene_names"] == "FWD"
    assert parsed[0]["nearest_tss_gene_name"] == "REV"
    assert parsed[0]["nearest_tss_distance"] == "730"
    # Nothing to annotate when the liftover failed or nothing mapped.
    for row in parsed[1:]:
        assert row["gene_names"] == "" and row["nearest_tss_distance"] == ""
