"""polycomb backends that resolve genes and proteins against the reference tables.

Installing this package with the ``polycomb`` extra registers the backends
through the ``polycomb.backends`` entry point. They replace polycomb's built-in
``resolve_genes`` and ``resolve_proteins`` for human and mouse, and hand any
other organism to the built-in backend.

Configuration, from the environment (polycomb's own settings are not used):

- ``REFERENCE_DB_URI``: the LanceDB URI holding the tables, e.g.
  ``s3://<bucket>/<path>`` or a local directory.
- ``REFERENCE_DB_STORAGE_OPTIONS``: optional JSON object-store options, such as
  read-only R2 credentials: ``{"aws_access_key_id": ..., "aws_secret_access_key":
  ..., "aws_endpoint": "https://<account>.r2.cloudflarestorage.com",
  "aws_region": "auto"}``.

Option callers can pass to either tool: ``snapshot``, the name of a build to
pin to (e.g. ``"ensembl-116_uniprot-2026_04"``). Default: the latest build.

Each input resolves with one query per 500 distinct inputs. Matching is exact
and case-insensitive. Among the matches, an Ensembl ID, symbol, accession or
recommended name outranks a synonym. Confidence follows polycomb's built-in
backends: 1.0 for one best match by a primary name, 0.9 for one best match by
a synonym, 0.7 when several targets tie for best (each is listed in
``alternatives``).
"""

from __future__ import annotations

import functools
import json
import os
import re
from collections import defaultdict
from collections.abc import Callable, Iterable
from typing import Any

import lancedb
from polycomb.resolvers.backends import Backend, get_builtin
from polycomb.types import (
    GeneResolution,
    ProteinResolution,
    Resolution,
    ResolutionReport,
)

from .tables import (
    GENE_ALIAS_TIERS,
    GENE_ALIASES,
    ORGANISMS,
    PROTEIN_ALIAS_TIERS,
    PROTEIN_ALIASES,
    PROTEINS,
)

GENES_TOOL = "resolve_genes"
PROTEINS_TOOL = "resolve_proteins"
_OPTIONS = frozenset({"snapshot"})
_CHUNK = 500

_ORGANISM_NAMES = {
    name: o.scientific_name
    for o in ORGANISMS.values()
    for name in (o.scientific_name, o.common_name)
}
# Version suffixes: ENSG00000141510.17, and UniProt isoforms such as P04637-2.
_ENSEMBL_ID = re.compile(r"^(ENS[A-Z]*[GTP]\d{11})(?:\.\d+)?$", re.IGNORECASE)
_ENSEMBL_GENE_ID = re.compile(r"^ENS[A-Z]*G\d{11}(?:\.\d+)?$", re.IGNORECASE)
_UNIPROT_ISOFORM = re.compile(
    r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})-\d+$",
    re.IGNORECASE,
)

_GENE_LANES = {
    "symbol": frozenset({"symbol", "synonym"}),
    "ensembl_id": frozenset({"ensembl_gene_id"}),
}
_PROTEIN_LANES = {
    "accession": frozenset(
        {"accession", *(t for t in PROTEIN_ALIAS_TIERS if t.startswith("ensembl_"))}
    ),
    "name": frozenset(
        t
        for t in PROTEIN_ALIAS_TIERS
        if t != "accession" and not t.startswith("ensembl_")
    ),
}


def scientific_name(organism: str | None) -> str | None:
    """``homo_sapiens`` or ``mus_musculus`` for any name of them, else None."""
    if not organism:
        return None
    return _ORGANISM_NAMES.get(organism.strip().lower().replace(" ", "_"))


def _key(value: str, *, isoforms: bool = False) -> str:
    """Lowercased lookup key, without an Ensembl version suffix and, with
    ``isoforms``, without a UniProt isoform suffix."""
    value = value.strip()
    for pattern in (_ENSEMBL_ID, _UNIPROT_ISOFORM) if isoforms else (_ENSEMBL_ID,):
        if match := pattern.match(value):
            value = match.group(1)
    return value.lower()


def _sql_string(value: str) -> str:
    return "'" + value.replace("'", "''") + "'"


URI_VAR = "REFERENCE_DB_URI"
STORAGE_OPTIONS_VAR = "REFERENCE_DB_STORAGE_OPTIONS"


@functools.cache
def _connect(uri: str, storage_options: str | None) -> lancedb.DBConnection:
    options = json.loads(storage_options) if storage_options else None
    return lancedb.connect(uri, storage_options=options)


def _db() -> lancedb.DBConnection:
    """The reference tables' database, from the environment."""
    uri = os.environ.get(URI_VAR)
    if not uri:
        raise RuntimeError(
            f"Set {URI_VAR} (and {STORAGE_OPTIONS_VAR} for object storage) to "
            "use the metadata-servers gene and protein backends"
        )
    # Keyed on the values, so changing the environment opens a new connection.
    return _connect(uri, os.environ.get(STORAGE_OPTIONS_VAR) or None)


def _open(name: str, snapshot: str | None):
    table = _db().open_table(name)
    if snapshot is not None:
        table.checkout(snapshot)
    return table


def _table_snapshot(table) -> str | None:
    value = (table.schema.metadata or {}).get(b"snapshot")
    return value.decode() if value else None


def _query(
    table, column: str, keys: Iterable[str], organism: str
) -> list[dict[str, Any]]:
    keys = sorted(set(keys))
    rows: list[dict[str, Any]] = []
    for i in range(0, len(keys), _CHUNK):
        in_list = ", ".join(_sql_string(k) for k in keys[i : i + _CHUNK])
        rows += (
            table.search()
            .where(
                f"{column} IN ({in_list}) AND organism = {_sql_string(organism)}",
                prefilter=True,
            )
            .limit(None)
            .to_arrow()
            .to_pylist()
        )
    return rows


def _pick(
    rows: list[dict[str, Any]], id_column: str, tiers: dict[str, int], rank: Callable
) -> tuple[dict[str, Any], float, list[str]]:
    """The best row, its confidence and the other targets, best first.

    ``rank`` orders the targets within a tier (lower is better).
    """
    best_rows: dict[str, dict[str, Any]] = {}
    for row in rows:  # one row per target: its best alias match
        current = best_rows.get(row[id_column])
        if current is None or tiers[row["alias_type"]] < tiers[current["alias_type"]]:
            best_rows[row[id_column]] = row
    ranked = sorted(
        best_rows.values(),
        key=lambda r: (tiers[r["alias_type"]], *rank(r), r[id_column]),
    )
    best = ranked[0]
    best_tier = tiers[best["alias_type"]]
    tied = sum(1 for r in ranked if tiers[r["alias_type"]] == best_tier)
    if tied > 1:
        confidence = 0.7
    else:
        confidence = 1.0 if best_tier == 0 else 0.9
    return best, confidence, [r[id_column] for r in ranked[1:]]


def _report(tool: str, results: list[Resolution]) -> ResolutionReport:
    resolved = sum(1 for r in results if r.resolved_value is not None)
    return ResolutionReport(
        tool=tool,
        total=len(results),
        resolved=resolved,
        unresolved=len(results) - resolved,
        ambiguous=sum(1 for r in results if r.alternatives),
        results=results,
    )


def _allowed(
    input_type: str, lanes: dict[str, frozenset[str]], auto: str | None
) -> frozenset[str]:
    """The alias types an input may match: its ``input_type``'s lane or, for
    ``"auto"``, the lane named by ``auto`` (None: every alias type)."""
    if input_type != "auto":
        return lanes[input_type]
    return lanes[auto] if auto else frozenset().union(*lanes.values())


# ---------------------------------------------------------------------------
# Genes
# ---------------------------------------------------------------------------


def _gene_rank(row: dict[str, Any]) -> tuple:
    return (row["biotype"] != "protein_coding",)


def resolve_genes(
    values: list[str],
    *,
    organism: str = "human",
    input_type: str = "auto",
    snapshot: str | None = None,
) -> ResolutionReport:
    species = scientific_name(organism)
    if species is None:
        return get_builtin(GENES_TOOL).resolve(
            values, organism=organism, input_type=input_type
        )

    keys = [_key(v) for v in values]
    table = _open(GENE_ALIASES, snapshot)
    by_alias: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in _query(table, "alias", (k for k in keys if k), species):
        by_alias[row["alias"]].append(row)

    results: list[Resolution] = []
    for value, key in zip(values, keys, strict=True):
        auto = "ensembl_id" if _ENSEMBL_GENE_ID.match(value.strip()) else "symbol"
        allowed = _allowed(input_type, _GENE_LANES, auto)
        rows = [r for r in by_alias.get(key, []) if r["alias_type"] in allowed]
        # Copies of a gene on alternate haplotypes and patches are not rivals
        # to its primary-assembly copy. A gene found only there still resolves.
        rows = [r for r in rows if r["primary_assembly"]] or rows
        if not rows:
            results.append(
                GeneResolution(
                    input_value=value,
                    resolved_value=None,
                    confidence=0.0,
                    source="none",
                    organism=organism,
                )
            )
            continue
        best, confidence, alternatives = _pick(
            rows, "ensembl_gene_id", GENE_ALIAS_TIERS, _gene_rank
        )
        results.append(
            GeneResolution(
                input_value=value,
                resolved_value=best["ensembl_gene_id"],
                confidence=confidence,
                source=f"ensembl:{best['alias_type']}",
                alternatives=alternatives,
                ensembl_gene_id=best["ensembl_gene_id"],
                symbol=best["symbol"],
                organism=organism,
                ncbi_gene_id=best["ncbi_gene_id"],
            )
        )
    return _report(GENES_TOOL, results)


# ---------------------------------------------------------------------------
# Proteins
# ---------------------------------------------------------------------------


def _protein_rank(row: dict[str, Any]) -> tuple:
    return (-(row["annotation_score"] or 0),)


def resolve_proteins(
    values: list[str],
    *,
    organism: str = "human",
    input_type: str = "auto",
    snapshot: str | None = None,
) -> ResolutionReport:
    species = scientific_name(organism)
    if species is None:
        return get_builtin(PROTEINS_TOOL).resolve(
            values, organism=organism, input_type=input_type
        )

    keys = [_key(v, isoforms=True) for v in values]
    aliases = _open(PROTEIN_ALIASES, snapshot)
    # Read sequences from the same build as the aliases, even while a newer
    # build is being written.
    proteins = _open(PROTEINS, snapshot or _table_snapshot(aliases))
    by_alias: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in _query(aliases, "alias", (k for k in keys if k), species):
        by_alias[row["alias"]].append(row)

    picks: list[tuple[dict[str, Any], float, list[str]] | None] = []
    for value, key in zip(values, keys, strict=True):
        allowed = _allowed(input_type, _PROTEIN_LANES, None)
        rows = [r for r in by_alias.get(key, []) if r["alias_type"] in allowed]
        picks.append(
            _pick(rows, "uniprot_id", PROTEIN_ALIAS_TIERS, _protein_rank)
            if rows
            else None
        )

    chosen = {p[0]["uniprot_id"] for p in picks if p is not None}
    sequences = {
        row["uniprot_id"]: row
        for row in _query(proteins, "uniprot_id", chosen, species)
    }
    results: list[Resolution] = []
    for value, pick in zip(values, picks, strict=True):
        if pick is None:
            results.append(
                ProteinResolution(
                    input_value=value,
                    resolved_value=None,
                    confidence=0.0,
                    source="none",
                    organism=organism,
                )
            )
            continue
        best, confidence, alternatives = pick
        protein = sequences.get(best["uniprot_id"], {})
        results.append(
            ProteinResolution(
                input_value=value,
                resolved_value=best["uniprot_id"],
                confidence=confidence,
                source=f"uniprot:{best['alias_type']}",
                alternatives=alternatives,
                uniprot_id=best["uniprot_id"],
                gene_name=best["gene_name"],
                protein_name=best["protein_name"],
                organism=organism,
                sequence=protein.get("sequence"),
                sequence_length=protein.get("sequence_length"),
            )
        )
    return _report(PROTEINS_TOOL, results)


def backends() -> list[Backend]:
    """Entry point for the ``polycomb.backends`` group."""
    return [
        Backend(
            tool=GENES_TOOL,
            resolve=resolve_genes,
            description=(
                "Ensembl gene IDs, symbols and synonyms (human, mouse) from the "
                "reference tables built by metadata-servers; other organisms use "
                "the built-in backend."
            ),
            options=_OPTIONS,
        ),
        Backend(
            tool=PROTEINS_TOOL,
            resolve=resolve_proteins,
            description=(
                "UniProt Swiss-Prot accessions, names and gene names, plus Ensembl "
                "IDs (human, mouse), from the reference tables built by "
                "metadata-servers; other organisms use the built-in backend."
            ),
            options=_OPTIONS,
        ),
    ]
