"""Genome builds the mapping server knows about.

All sequences come from GENCODE primary assemblies, which exclude alternate
haplotypes and patches: including those would report the same locus repeatedly.
URLs are pinned to a release so a rebuild is reproducible.
"""

from dataclasses import dataclass

_GENCODE = "https://ftp.ebi.ac.uk/pub/databases/gencode"
_UCSC = "https://hgdownload.soe.ucsc.edu/goldenPath"


@dataclass(frozen=True)
class Assembly:
    name: str
    ucsc_name: str
    organism: str
    fasta_url: str
    # Chain file that lifts this assembly to the organism's latest one. None if
    # this already is the latest.
    chain_url: str | None = None
    # Gene annotation, from the same release as the FASTA so contig names
    # agree. Only the latest assemblies have one: hits are annotated at their
    # position in the latest build.
    gtf_url: str | None = None


ASSEMBLIES = {
    a.name: a
    for a in [
        Assembly(
            "GRCh38",
            "hg38",
            "human",
            f"{_GENCODE}/Gencode_human/release_50/GRCh38.primary_assembly.genome.fa.gz",
            gtf_url=f"{_GENCODE}/Gencode_human/release_50/gencode.v50.primary_assembly.annotation.gtf.gz",
        ),
        Assembly(
            "GRCh37",
            "hg19",
            "human",
            f"{_GENCODE}/Gencode_human/release_49/GRCh37_mapping/GRCh37.primary_assembly.genome.fa.gz",
            f"{_UCSC}/hg19/liftOver/hg19ToHg38.over.chain.gz",
        ),
        Assembly(
            "GRCm39",
            "mm39",
            "mouse",
            f"{_GENCODE}/Gencode_mouse/release_M39/GRCm39.primary_assembly.genome.fa.gz",
            gtf_url=f"{_GENCODE}/Gencode_mouse/release_M39/gencode.vM39.primary_assembly.annotation.gtf.gz",
        ),
        Assembly(
            "GRCm38",
            "mm10",
            "mouse",
            f"{_GENCODE}/Gencode_mouse/release_M25/GRCm38.primary_assembly.genome.fa.gz",
            f"{_UCSC}/mm10/liftOver/mm10ToMm39.over.chain.gz",
        ),
    ]
}

LATEST = {"human": "GRCh38", "mouse": "GRCm39"}

_BY_ALIAS = {
    alias.lower(): a for a in ASSEMBLIES.values() for alias in (a.name, a.ucsc_name)
}


def resolve_assembly(organism: str, assembly: str | None = None) -> Assembly:
    """Look up a build by GRC or UCSC name; default to the organism's latest."""
    organism = organism.strip().lower()
    if organism not in LATEST:
        raise ValueError(
            f"Unknown organism {organism!r}; expected one of {sorted(LATEST)}"
        )
    if not assembly:
        return ASSEMBLIES[LATEST[organism]]
    found = _BY_ALIAS.get(assembly.strip().lower())
    if found is None or found.organism != organism:
        valid = [
            f"{a.name} ({a.ucsc_name})"
            for a in ASSEMBLIES.values()
            if a.organism == organism
        ]
        raise ValueError(
            f"Unknown {organism} assembly {assembly!r}; expected one of {valid}"
        )
    return found
