"""Parsing, liftover and CSV logic. Nothing here depends on Modal or bowtie."""

import csv
import io
import re
from collections.abc import Callable, Iterable
from dataclasses import asdict, dataclass, fields

from .annotation import Annotation

MIN_LENGTH = 15
MAX_LENGTH = 100

_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")

# An accession inside a contig name, e.g. GL000192.1, chr1_gl000192_random,
# chrUn_GL000195v1, chr1_KI270706v1_random.
_ACCESSION = re.compile(r"([A-Za-z]{2}\d{5,})(?:v\d+|\.\d+)?")


@dataclass(frozen=True)
class Hit:
    """A bowtie alignment. Coordinates are 0-based and half-open."""

    chrom: str
    start: int
    end: int
    strand: str
    mismatches: int


@dataclass
class Row:
    """One CSV line. Coordinates are 1-based and inclusive."""

    query_id: int
    sequence: str
    # What bowtie actually aligned: the sequence itself, or it without its
    # first base when that base was an appended G.
    aligned_sequence: str
    status: str  # mapped, mapped_trimmed, unmapped or invalid
    n_hits: int = 0
    truncated: bool = False  # more hits exist than were reported
    mismatches: int | None = None
    assembly: str = ""
    chrom: str = ""
    start: int | None = None
    end: int | None = None
    strand: str = ""
    # lifted, sequence_changed, failed, no_chain, or empty if none was needed
    liftover_status: str = ""
    latest_assembly: str = ""
    latest_chrom: str = ""
    latest_start: int | None = None
    latest_end: int | None = None
    latest_strand: str = ""
    # Annotation of the latest_* position. Lists are joined with ";" and the
    # gene_* columns run in parallel, one entry per overlapping gene.
    gene_ids: str = ""
    gene_names: str = ""
    gene_types: str = ""
    gene_features: str = ""  # per gene: CDS, exon or intron
    canonical_exons: str = ""  # per gene: exon number in its canonical transcript
    promoter_gene_ids: str = ""
    promoter_gene_names: str = ""
    nearest_tss_gene_id: str = ""
    nearest_tss_gene_name: str = ""
    nearest_tss_distance: int | None = None  # negative is upstream of the TSS


def contig_key(name: str) -> str | None:
    """Canonical key for a scaffold, so GENCODE and UCSC names can be matched.

    GENCODE assemblies name scaffolds by accession (GL000192.1) while UCSC
    chain files spell the same scaffold chr1_gl000192_random, so a liftover
    lookup fails unless the names are reconciled. Returns None for a plain
    chromosome, which both sources name alike.
    """
    match = _ACCESSION.search(name)
    return match.group(1).lower() if match else None


def alias_map(names: Iterable[str], targets: Iterable[str]) -> dict[str, str]:
    """Map each name in `names` to the equivalent name in `targets`.

    Only scaffolds whose spelling actually differs are included.
    """
    by_key = {}
    for target in targets:
        key = contig_key(target)
        if key:
            by_key[key] = target
    known = set(by_key.values())
    aliases = {}
    for name in names:
        if name in known:
            continue
        key = contig_key(name)
        if key and key in by_key:
            aliases[name] = by_key[key]
    return aliases


def parse_sequences(sequences: str | Iterable[str]) -> list[str]:
    """Split on newlines, commas and whitespace; uppercase; convert RNA to DNA."""
    if not isinstance(sequences, str):
        sequences = "\n".join(sequences)
    tokens = re.split(r"[\s,]+", sequences)
    return [t.upper().replace("U", "T") for t in tokens if t]


def is_valid(sequence: str) -> bool:
    return MIN_LENGTH <= len(sequence) <= MAX_LENGTH and set(sequence) <= set("ACGT")


def reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def parse_bowtie_output(text: str) -> dict[int, list[Hit]]:
    """Parse bowtie 1's default (non-SAM) output, keyed by query id."""
    hits: dict[int, list[Hit]] = {}
    for line in text.splitlines():
        name, strand, chrom, offset, seq, _quals, _others, mismatches = line.split("\t")
        start = int(offset)
        hits.setdefault(int(name), []).append(
            Hit(
                chrom=chrom,
                start=start,
                end=start + len(seq),
                strand=strand,
                mismatches=len(mismatches.split(",")) if mismatches else 0,
            )
        )
    return hits


# Same contract as pyliftover's LiftOver.convert_coordinate: (chrom, 0-based
# position) -> [(chrom, position, strand, score), ...] best first, or None.
Convert = Callable[[str, int], list[tuple[str, int, str, int]] | None]
# (chrom, start, end) -> forward-strand sequence, or None if not in the genome.
Fetch = Callable[[str, int, int], str | None]


def lift_hit(
    hit: Hit, sequence: str, convert: Convert, fetch: Fetch
) -> tuple[str, Hit | None]:
    """Lift a hit to another assembly and check the query still matches there."""
    if hit.chrom == "chrM":
        # UCSC's hg19 chrM is a different sequence from GENCODE's, so its chain
        # does not apply. GENCODE's chrM is the same across the builds we have;
        # the sequence check below guards that assumption.
        lifted = hit
    else:
        first = convert(hit.chrom, hit.start)
        last = convert(hit.chrom, hit.end - 1)
        if first is None or last is None:
            # The chain file does not cover this contig at all.
            return "no_chain", None
        if not first or not last:
            return "failed", None
        chrom, a, chain_strand, _ = first[0]
        last_chrom, b, last_strand, _ = last[0]
        if (chrom, chain_strand) != (last_chrom, last_strand):
            return "failed", None
        # An indel between the builds inside the hit changes its span.
        expected = hit.end - hit.start - 1
        if b - a != (expected if chain_strand == "+" else -expected):
            return "failed", None
        strand = hit.strand
        if chain_strand == "-":
            strand = "-" if strand == "+" else "+"
        start = min(a, b)
        lifted = Hit(chrom, start, start + expected + 1, strand, hit.mismatches)

    target = fetch(lifted.chrom, lifted.start, lifted.end)
    if target is None or len(target) != len(sequence):
        return "failed", None
    target = target.upper()
    if lifted.strand == "-":
        target = reverse_complement(target)
    distance = sum(x != y for x, y in zip(sequence, target, strict=True))
    status = "lifted" if distance <= hit.mismatches else "sequence_changed"
    return status, lifted


def build_rows(
    sequences: list[str],
    hits: dict[int, list[Hit]],
    assembly: str,
    latest_assembly: str,
    max_hits: int,
    lift: Callable[[Hit, str], tuple[str, Hit | None]] | None,
    trimmed: set[int] | None = None,
    annotate: Callable[[Hit], Annotation] | None = None,
) -> list[Row]:
    """Combine queries and hits, so that every query yields at least one row.

    `hits` should be produced with a limit of max_hits + 1, so that a longer
    list than max_hits shows there were more. `lift` is None when `assembly` is
    already the latest, in which case the latest_* columns repeat the mapping.
    `trimmed` holds the ids of queries whose hits came from a retry without the
    first base; their rows report the trimmed sequence and length. `annotate`
    describes the genes at a position in the latest assembly.
    """
    trimmed = trimmed or set()
    rows = []
    for query_id, sequence in enumerate(sequences):
        if not is_valid(sequence):
            rows.append(Row(query_id, sequence, sequence, "invalid"))
            continue
        aligned = sequence[1:] if query_id in trimmed else sequence
        found = hits.get(query_id, [])
        if not found:
            rows.append(Row(query_id, sequence, aligned, "unmapped", assembly=assembly))
            continue
        truncated = len(found) > max_hits
        kept = sorted(
            found[:max_hits], key=lambda h: (h.mismatches, h.chrom, h.start, h.strand)
        )
        for hit in kept:
            row = Row(
                query_id,
                sequence,
                aligned,
                "mapped_trimmed" if query_id in trimmed else "mapped",
                n_hits=len(kept),
                truncated=truncated,
                mismatches=hit.mismatches,
                assembly=assembly,
                chrom=hit.chrom,
                start=hit.start + 1,
                end=hit.end,
                strand=hit.strand,
                latest_assembly=latest_assembly,
            )
            latest: Hit | None = hit
            if lift is not None:
                row.liftover_status, latest = lift(hit, aligned)
            if latest is not None:
                row.latest_chrom = latest.chrom
                row.latest_start = latest.start + 1
                row.latest_end = latest.end
                row.latest_strand = latest.strand
                if annotate is not None:
                    _add_annotation(row, annotate(latest))
            rows.append(row)
    return rows


def _add_annotation(row: Row, found: Annotation) -> None:
    for name, value in asdict(found).items():
        setattr(row, name, ";".join(value) if isinstance(value, list) else value)


def to_csv(rows: list[Row]) -> str:
    out = io.StringIO()
    writer = csv.DictWriter(
        out, fieldnames=[f.name for f in fields(Row)], lineterminator="\n"
    )
    writer.writeheader()
    for row in rows:
        writer.writerow(asdict(row))
    return out.getvalue()
