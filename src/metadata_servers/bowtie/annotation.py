"""Gene annotation of mapped hits. Nothing here depends on Modal or pysam.

A GENCODE GTF is reduced to two sorted BED-like tables: `features` (gene
spans, exons and coding segments) and `tss` (one base per gene, the transcription
start site of its canonical transcript). The server indexes both with tabix; the functions here only need
something that returns the rows overlapping a region.
"""

import re
from collections.abc import Callable, Iterable, Iterator
from dataclasses import astuple, dataclass

# A hit counts as in a gene's promoter when it lies within this many bases
# upstream or downstream of the gene's transcription start site. The range covers where CRISPRi and CRISPRa guides are designed.
PROMOTER_UPSTREAM = 1000
PROMOTER_DOWNSTREAM = 500
# How far to look for the nearest TSS, widening only when nothing is found.
TSS_WINDOWS = (1_000, 10_000, 100_000, 1_000_000)

_GENE_ID = re.compile(r'gene_id "([^"]+)"')
_GENE_NAME = re.compile(r'gene_name "([^"]+)"')
_GENE_TYPE = re.compile(r'gene_(?:type|biotype) "([^"]+)"')
_EXON_NUMBER = re.compile(r'exon_number "?(\d+)')
_CANONICAL = 'tag "Ensembl_canonical"'


@dataclass(frozen=True)
class Feature:
    """One row of either table. Coordinates are 0-based and half-open."""

    chrom: str
    start: int
    end: int
    strand: str
    kind: str  # gene, exon, CDS or tss
    gene_id: str  # without its version suffix
    gene_name: str
    gene_type: str
    # Only for an exon of the gene's Ensembl canonical transcript.
    exon_number: str = ""

    def to_line(self) -> str:
        return "\t".join(str(value) for value in astuple(self))

    @classmethod
    def from_fields(cls, fields: Iterable[str]) -> "Feature":
        chrom, start, end, *rest = fields
        return cls(chrom, int(start), int(end), *rest)


@dataclass
class Annotation:
    """What is known about one hit. The gene_* lists run in parallel."""

    gene_ids: list[str]
    gene_names: list[str]
    gene_types: list[str]
    # Per gene: CDS, exon (UTR or non-coding exon) or intron.
    gene_features: list[str]
    # Per gene: exon number in the canonical transcript, or "" if not in one.
    canonical_exons: list[str]
    promoter_gene_ids: list[str]
    promoter_gene_names: list[str]
    nearest_tss_gene_id: str = ""
    nearest_tss_gene_name: str = ""
    # Bases from the nearest TSS to the hit: negative upstream of the TSS,
    # positive downstream (in the direction of transcription), 0 if on it.
    nearest_tss_distance: int | None = None


# (chrom, start, end) -> the features overlapping that 0-based half-open region.
Lookup = Callable[[str, int, int], Iterable[Feature]]


def read_gtf(lines: Iterable[str]) -> tuple[list[Feature], list[Feature]]:
    """Reduce a GENCODE GTF to sorted (features, tss) tables.

    Identical exons and coding segments shared by several transcripts of a
    gene are kept once. A gene's start site is that of its Ensembl canonical
    transcript: counting every transcript's start would put much of a gene
    body within reach of some "promoter". A gene with no canonical transcript
    tagged keeps the start of every transcript.
    """
    genes: list[Feature] = []
    # (chrom, start, end, strand, kind, gene_id, name, type) -> exon number
    parts: dict[tuple, str] = {}
    # gene_id -> start sites of (canonical transcripts, all transcripts)
    starts: dict[str, tuple[set[Feature], set[Feature]]] = {}
    for line in lines:
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 9 or fields[2] not in ("gene", "transcript", "exon", "CDS"):
            continue
        chrom, _source, kind, first, last, _score, strand, _phase, attrs = fields
        start, end = int(first) - 1, int(last)
        gene_id = _GENE_ID.search(attrs)
        if gene_id is None:
            continue
        name = _GENE_NAME.search(attrs)
        biotype = _GENE_TYPE.search(attrs)
        gene = (
            gene_id.group(1).split(".")[0],
            name.group(1) if name else "",
            biotype.group(1) if biotype else "",
        )
        if kind == "gene":
            genes.append(Feature(chrom, start, end, strand, "gene", *gene))
        elif kind == "transcript":
            site = start if strand == "+" else end - 1
            tss = Feature(chrom, site, site + 1, strand, "tss", *gene)
            canonical, every = starts.setdefault(gene[0], (set(), set()))
            every.add(tss)
            if _CANONICAL in attrs:
                canonical.add(tss)
        else:
            key = (chrom, start, end, strand, kind, *gene)
            number = ""
            if kind == "exon" and _CANONICAL in attrs:
                found = _EXON_NUMBER.search(attrs)
                number = found.group(1) if found else ""
            parts[key] = parts.get(key) or number

    def order(feature: Feature):
        return feature.chrom, feature.start, feature.end, feature.gene_id

    features = genes + [Feature(*key, number) for key, number in parts.items()]
    sites = [tss for canonical, every in starts.values() for tss in canonical or every]
    return sorted(features, key=order), sorted(sites, key=order)


def to_lines(features: Iterable[Feature]) -> Iterator[str]:
    for feature in features:
        yield feature.to_line() + "\n"


def tss_distance(site: Feature, start: int, end: int) -> int:
    """Signed distance from a TSS to the nearest base of the hit [start, end)."""
    if end <= site.start:
        offset = end - 1 - site.start
    elif start > site.start:
        offset = start - site.start
    else:
        return 0
    return offset if site.strand == "+" else -offset


def annotate(
    chrom: str, start: int, end: int, features: Lookup, tss: Lookup
) -> Annotation:
    """Describe the genes a hit overlaps and the start sites it is close to."""
    genes: dict[str, Feature] = {}
    coding: set[str] = set()
    exonic: set[str] = set()
    numbers: dict[str, set[int]] = {}
    for feature in features(chrom, start, end):
        if feature.kind == "gene":
            genes[feature.gene_id] = feature
        elif feature.kind == "CDS":
            coding.add(feature.gene_id)
        elif feature.kind == "exon":
            exonic.add(feature.gene_id)
            if feature.exon_number:
                numbers.setdefault(feature.gene_id, set()).add(int(feature.exon_number))
    ordered = sorted(genes.values(), key=lambda g: (g.start, g.end, g.gene_id))
    result = Annotation(
        gene_ids=[g.gene_id for g in ordered],
        gene_names=[g.gene_name for g in ordered],
        gene_types=[g.gene_type for g in ordered],
        gene_features=[
            "CDS"
            if g.gene_id in coding
            else "exon"
            if g.gene_id in exonic
            else "intron"
            for g in ordered
        ],
        # A hit across an exon boundary can touch two exons of one transcript.
        canonical_exons=[
            ",".join(str(n) for n in sorted(numbers.get(g.gene_id, ())))
            for g in ordered
        ],
        promoter_gene_ids=[],
        promoter_gene_names=[],
    )

    for i, window in enumerate(TSS_WINDOWS):
        # Per gene, its start site closest to the hit.
        closest: dict[str, tuple[int, Feature]] = {}
        for site in tss(chrom, max(0, start - window), end + window):
            distance = tss_distance(site, start, end)
            known = closest.get(site.gene_id)
            if known is None or abs(distance) < abs(known[0]):
                closest[site.gene_id] = (distance, site)
        ranked = sorted(
            closest.values(), key=lambda pair: (abs(pair[0]), pair[1].gene_id)
        )
        if i == 0:
            # The first window is wide enough to hold every promoter the hit
            # could be in.
            assert window >= max(PROMOTER_UPSTREAM, PROMOTER_DOWNSTREAM)
            promoters = [
                site
                for distance, site in ranked
                if -PROMOTER_UPSTREAM <= distance <= PROMOTER_DOWNSTREAM
            ]
            result.promoter_gene_ids = [site.gene_id for site in promoters]
            result.promoter_gene_names = [site.gene_name for site in promoters]
        if ranked:
            # Anything outside the window is farther away than all inside it.
            distance, site = ranked[0]
            result.nearest_tss_gene_id = site.gene_id
            result.nearest_tss_gene_name = site.gene_name
            result.nearest_tss_distance = distance
            break
    return result
