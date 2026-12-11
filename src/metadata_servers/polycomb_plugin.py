"""polycomb backend that resolves guide RNAs with the bowtie mapping server.

Installing this package with the ``polycomb`` extra registers the backend
through the ``polycomb.backends`` entry point, which makes it replace polycomb's
built-in BLAT + Ensembl resolver for ``resolve_guide_sequences``.

Configuration, from the environment:

- ``MODAL_KEY`` / ``MODAL_SECRET``: a Modal proxy token for the endpoint.
- ``BOWTIE_MAPPING_URL``: the ``map_sequences`` endpoint. Optional; without it
  the URL is looked up from the deployed ``bowtie-mapping`` app, which needs
  Modal credentials.

Options callers can pass to ``resolve_guide_sequences``: ``assembly`` (the
build the guides were designed against, GRC or UCSC name; default the latest),
``trim_appended_g``, ``mismatches`` and ``max_hits``. Coordinates are always
reported in the organism's latest build.
"""

from __future__ import annotations

import csv
import functools
import io
import os
from typing import Any

import requests
from polycomb.resolvers import (
    Disambiguation,
    LookupHit,
    ResolverContext,
    ResolverPipeline,
)
from polycomb.resolvers.backends import Backend
from polycomb.types import GuideRnaResolution

from metadata_servers.bowtie.assemblies import ASSEMBLIES, resolve_assembly
from metadata_servers.bowtie.mapping import is_valid

TOOL = "resolve_guide_sequences"
APP_NAME = "bowtie-mapping"
ENDPOINT_NAME = "map_sequences"
# Sequences per request. The server takes up to 200,000; smaller requests keep
# each one well inside its timeout.
BATCH_SIZE = 50_000
REQUEST_TIMEOUT = (30, 25 * 60)  # connect, read (seconds)

_MAPPED = {"mapped", "mapped_trimmed"}
_OPTIONS = frozenset({"assembly", "trim_appended_g", "mismatches", "max_hits"})
_ORGANISM_ALIASES = {
    "homo sapiens": "human",
    "hsapiens": "human",
    "homo_sapiens": "human",
    "mus musculus": "mouse",
    "mmusculus": "mouse",
    "mus_musculus": "mouse",
}
# Overlapping genes are ranked by what the hit falls in, then coding first.
_FEATURE_RANK = {"CDS": 0, "exon": 1, "intron": 2}
_FEATURE_CONTEXT = {"CDS": "exon", "exon": "exon", "intron": "intron"}


# ---------------------------------------------------------------------------
# HTTP client
# ---------------------------------------------------------------------------


@functools.cache
def _endpoint_url() -> str:
    url = os.environ.get("BOWTIE_MAPPING_URL")
    if url:
        return url
    try:
        import modal

        return modal.Function.from_name(APP_NAME, ENDPOINT_NAME).get_web_url()
    except Exception as exc:
        raise RuntimeError(
            "Set BOWTIE_MAPPING_URL to the bowtie-mapping map_sequences endpoint "
            "(could not look it up from Modal)"
        ) from exc


def _auth_headers() -> dict[str, str]:
    key = os.environ.get("MODAL_KEY")
    secret = os.environ.get("MODAL_SECRET")
    if not key or not secret:
        raise RuntimeError(
            "Set MODAL_KEY and MODAL_SECRET to a Modal proxy token to use the "
            "bowtie mapping backend"
        )
    return {"Modal-Key": key, "Modal-Secret": secret}


def _post(body: dict[str, Any]) -> str:
    """POST one request and return the CSV text."""
    # requests follows Modal's 303 for long requests with a GET, as it should.
    response = requests.post(
        _endpoint_url(), json=body, headers=_auth_headers(), timeout=REQUEST_TIMEOUT
    )
    if response.status_code == 422:
        raise ValueError(f"bowtie mapping server rejected the request: {response.text}")
    response.raise_for_status()
    return response.text


def map_sequences(sequences: list[str], **options: Any) -> list[dict[str, str]]:
    """Map sequences and return the server's CSV rows, in batches."""
    rows: list[dict[str, str]] = []
    for offset in range(0, len(sequences), BATCH_SIZE):
        batch = sequences[offset : offset + BATCH_SIZE]
        text = _post({"sequences": batch, **options})
        for row in csv.DictReader(io.StringIO(text)):
            query_id = int(row["query_id"])
            if row["sequence"] != batch[query_id]:
                raise RuntimeError(
                    f"bowtie mapping server returned {row['sequence']!r} for query "
                    f"{query_id}, expected {batch[query_id]!r}"
                )
            row["query_id"] = str(offset + query_id)
            rows.append(row)
    return rows


# ---------------------------------------------------------------------------
# Pipeline stages
# ---------------------------------------------------------------------------


def _normalize(value: str, ctx: ResolverContext) -> str:
    """Match the server's own parsing: uppercase, RNA to DNA."""
    return value.strip().upper().replace("U", "T")


def _organism(ctx: ResolverContext) -> str:
    organism = (ctx.organism or "").strip().lower()
    return _ORGANISM_ALIASES.get(organism, organism)


def _request_options(ctx: ResolverContext) -> dict[str, Any]:
    organism = _organism(ctx)
    # Raises ValueError for an unknown organism or assembly before any request.
    spec = resolve_assembly(organism, ctx.extras.get("assembly"))
    options: dict[str, Any] = {"organism": organism, "assembly": spec.name}
    for name in ("trim_appended_g", "mismatches", "max_hits"):
        if ctx.extras.get(name) is not None:
            options[name] = ctx.extras[name]
    return options


class BowtieLookup:
    """One batched call to the server for every distinct sequence.

    Every key gets a hit whose candidates are its CSV rows, so the
    disambiguator sees unmapped and invalid sequences too and can say why they
    did not resolve.
    """

    def lookup(
        self, keys: list[str], ctx: ResolverContext
    ) -> dict[str, LookupHit | None]:
        options = _request_options(ctx)
        # Only well-formed sequences are sent: the server splits strings on
        # commas and whitespace, which would shift every later query id.
        valid = [key for key in keys if is_valid(key)]
        rows = map_sequences(valid, **options) if valid else []
        by_key: dict[str, list[dict[str, str]]] = {}
        for row in rows:
            by_key.setdefault(valid[int(row["query_id"])], []).append(row)
        return {
            key: LookupHit(
                key=key,
                candidates=by_key.get(key) or [{"sequence": key, "status": "invalid"}],
                source="bowtie_mapping",
            )
            for key in keys
        }


def _int(value: str | None) -> int | None:
    return int(value) if value not in (None, "") else None


def _locus(row: dict[str, str]) -> str:
    return f"{row['latest_chrom']}:{row['latest_start']}-{row['latest_end']}"


def _hit_label(row: dict[str, str]) -> str:
    if not row.get("latest_chrom"):
        return f"{row['chrom']}:{row['start']}-{row['end']} ({row['assembly']}, not lifted)"
    _, gene, _, _ = _pick_gene(row)
    label = f"{_locus(row)}({row['latest_strand']})"
    return f"{label} {gene}" if gene else label


class BowtieDisambiguator:
    """Pick the best hit. Confidence falls with the number of hits."""

    def pick(self, hit: LookupHit, ctx: ResolverContext) -> Disambiguation:
        rows = hit.candidates
        status = rows[0]["status"]
        if status not in _MAPPED:
            return Disambiguation(
                chosen=None, confidence=0.0, source=f"bowtie_{status}"
            )
        # Fewest mismatches, then hits that lifted cleanly into the latest build.
        ranked = sorted(
            rows,
            key=lambda r: (
                int(r["mismatches"]),
                not r["latest_chrom"],
                r["liftover_status"] == "sequence_changed",
            ),
        )
        best = ranked[0]
        if not best["latest_chrom"]:
            return Disambiguation(
                chosen=None,
                confidence=0.0,
                source=f"bowtie_liftover_{best['liftover_status']}",
            )
        n_hits = len(ranked) + (1 if best["truncated"] == "True" else 0)
        return Disambiguation(
            chosen=best,
            confidence=1.0 / n_hits,
            source=f"bowtie_{status}",
            alternatives=[_hit_label(r) for r in ranked[1:]],
        )


def _split(value: str) -> list[str]:
    return value.split(";") if value else []


def _parallel(row: dict[str, str], ids: str, *columns: str) -> list[tuple[str, ...]]:
    """Zip a ``;``-joined id column with columns that run parallel to it.

    A parallel column of one empty entry is the empty string, so split each by
    the id count rather than by whether it is empty.
    """
    id_list = _split(row[ids])
    split = [row[c].split(";") if id_list else [] for c in columns]
    return list(zip(id_list, *split, strict=True))


def _pick_gene(row: dict[str, str]) -> tuple[str | None, str | None, str, list[str]]:
    """Return (gene_id, gene_name, target_context, other gene names).

    A gene whose promoter holds the hit outranks one the hit overlaps.
    """
    promoters = _parallel(row, "promoter_gene_ids", "promoter_gene_names")
    if promoters:  # nearest TSS first
        gene_id, name = promoters[0]
        return gene_id, name or None, "promoter", [n for _, n in promoters[1:] if n]

    genes = _parallel(row, "gene_ids", "gene_names", "gene_types", "gene_features")
    if not genes:
        return None, None, "intergenic", []
    genes.sort(key=lambda g: (_FEATURE_RANK.get(g[3], 3), g[2] != "protein_coding"))
    gene_id, name, _type, feature = genes[0]
    others = [g[1] for g in genes[1:] if g[1]]
    return gene_id, name or None, _FEATURE_CONTEXT.get(feature, "other"), others


class BowtieResultBuilder:
    def build(
        self,
        key: str,
        original: str,
        picked: Disambiguation | None,
        ctx: ResolverContext,
    ) -> GuideRnaResolution:
        if picked is None or picked.chosen is None:
            return GuideRnaResolution(
                input_value=original,
                resolved_value=None,
                confidence=0.0,
                source=picked.source if picked is not None else "none",
            )
        row = picked.chosen
        gene_id, gene_name, context, other_genes = _pick_gene(row)
        if gene_id is None:
            gene_factor = 0.5  # located, but no gene to attribute it to
        elif other_genes:
            gene_factor = 0.9
        else:
            gene_factor = 1.0
        if row["liftover_status"] == "sequence_changed":
            gene_factor *= 0.5  # the latest build's sequence differs at this locus

        length = len(row["sequence"])
        identity = (len(row["aligned_sequence"]) - int(row["mismatches"])) / length
        return GuideRnaResolution(
            input_value=original,
            resolved_value=gene_name or _locus(row),
            confidence=picked.confidence * gene_factor,
            source=picked.source,
            alternatives=other_genes + picked.alternatives,
            chromosome=row["latest_chrom"],
            target_start=_int(row["latest_start"]),
            target_end=_int(row["latest_end"]),
            target_strand=row["latest_strand"],
            intended_gene_name=gene_name,
            intended_ensembl_gene_id=gene_id,
            target_context=context,
            # UCSC name, as polycomb's built-in backend reports it.
            assembly=ASSEMBLIES[row["latest_assembly"]].ucsc_name,
            # Percent of the input sequence that matches the genome, which is
            # what BLAT's percent match measured.
            blat_pct_match=round(100 * identity, 2),
        )


guide_pipeline: ResolverPipeline[GuideRnaResolution] = ResolverPipeline(
    tool=TOOL,
    result_builder=BowtieResultBuilder(),
    preprocessor=_normalize,
    local_lookup=BowtieLookup(),
    disambiguator=BowtieDisambiguator(),
)


def backends() -> list[Backend]:
    """Entry point for the ``polycomb.backends`` group."""
    return [
        Backend(
            tool=TOOL,
            pipeline=guide_pipeline,
            description=(
                "bowtie mapping server on Modal: exact (or up to 3-mismatch) bowtie "
                "alignment, liftover to the latest build, GENCODE gene annotation."
            ),
            options=_OPTIONS,
        )
    ]
