"""Tests for the polycomb backend plugin.

Server responses are built with the server's own Row/to_csv, so they stay in
step with its CSV format. The live test runs only with BOWTIE_LIVE=1 and the
Modal proxy-token env vars set.
"""

import os

import pytest

pytest.importorskip("polycomb")

from polycomb import resolve_guide_sequences
from polycomb.resolvers.backends import get_backend, use_backend

from metadata_servers import polycomb_plugin
from metadata_servers.bowtie.mapping import Row, to_csv

SEQ = "GACCGGAACGATCTCGCGTA"
OTHER = "GGCACTGCGGCTGGAGGTGG"


def _hit(query_id, sequence, **fields):
    defaults = {
        "aligned_sequence": sequence,
        "status": "mapped",
        "n_hits": 1,
        "mismatches": 0,
        "assembly": "GRCh38",
        "chrom": "chr17",
        "start": 7_676_000,
        "end": 7_676_019,
        "strand": "+",
        "latest_assembly": "GRCh38",
        "latest_chrom": "chr17",
        "latest_start": 7_676_000,
        "latest_end": 7_676_019,
        "latest_strand": "+",
    }
    return Row(query_id, sequence, **{**defaults, **fields})


@pytest.fixture
def server(monkeypatch):
    """Fake the endpoint: answer each request from a sequence -> rows table."""
    calls = []
    responses: dict[str, list[dict]] = {}

    def fake_post(body):
        calls.append(body)
        rows = []
        for query_id, sequence in enumerate(body["sequences"]):
            specs = responses.get(sequence, [{"status": "unmapped"}])
            for spec in specs:
                if spec.get("status") in ("unmapped", "invalid"):
                    rows.append(Row(query_id, sequence, sequence, spec["status"]))
                else:
                    rows.append(_hit(query_id, sequence, **spec))
        return to_csv(rows)

    monkeypatch.setattr(polycomb_plugin, "_post", fake_post)
    with use_backend(polycomb_plugin.backends()[0]):
        yield responses, calls


def test_entry_point_is_installed():
    assert get_backend("resolve_guide_sequences").source == "bowtie"


def test_unique_hit_in_cds(server):
    responses, calls = server
    responses[SEQ] = [
        {
            "gene_ids": "ENSG1",
            "gene_names": "TP53",
            "gene_types": "protein_coding",
            "gene_features": "CDS",
        }
    ]
    report = resolve_guide_sequences([SEQ.lower(), SEQ], organism="Homo sapiens")
    assert len(calls) == 1 and calls[0]["sequences"] == [SEQ]  # deduplicated
    assert calls[0]["organism"] == "human" and calls[0]["assembly"] == "GRCh38"
    result = report.results[0]
    assert result.input_value == SEQ.lower()
    assert result.resolved_value == "TP53"
    assert result.confidence == 1.0
    assert result.source == "bowtie_mapped"
    assert (result.chromosome, result.target_start, result.target_end) == (
        "chr17",
        7_676_000,
        7_676_019,
    )
    assert result.intended_ensembl_gene_id == "ENSG1"
    assert result.target_context == "exon"
    assert result.assembly == "hg38"
    assert result.blat_pct_match == 100.0


def test_promoter_outranks_overlapping_gene(server):
    responses, _ = server
    responses[SEQ] = [
        {
            "gene_ids": "ENSG1",
            "gene_names": "WRAP53",
            "gene_types": "protein_coding",
            "gene_features": "intron",
            "promoter_gene_ids": "ENSG2;ENSG3",
            "promoter_gene_names": "TP53;",
        }
    ]
    result = resolve_guide_sequences([SEQ]).results[0]
    assert result.intended_gene_name == "TP53"
    assert result.intended_ensembl_gene_id == "ENSG2"
    assert result.target_context == "promoter"


def test_overlapping_genes_rank_coding_feature_first(server):
    responses, _ = server
    responses[SEQ] = [
        {
            "gene_ids": "ENSG1;ENSG2;ENSG3",
            "gene_names": "LNC1;TP53;WRAP53",
            "gene_types": "lncRNA;protein_coding;protein_coding",
            "gene_features": "exon;intron;exon",
        }
    ]
    result = resolve_guide_sequences([SEQ]).results[0]
    assert result.intended_gene_name == "WRAP53"
    assert result.target_context == "exon"
    assert result.confidence == 0.9
    assert result.alternatives == ["LNC1", "TP53"]


def test_intergenic_hit_resolves_to_locus(server):
    responses, _ = server
    responses[SEQ] = [{}]
    result = resolve_guide_sequences([SEQ]).results[0]
    assert result.resolved_value == "chr17:7676000-7676019"
    assert result.intended_gene_name is None
    assert result.target_context == "intergenic"
    assert result.confidence == 0.5


def test_multiple_hits_lower_confidence(server):
    responses, _ = server
    responses[SEQ] = [
        {"n_hits": 2, "mismatches": 1, "latest_chrom": "chr2"},
        {"n_hits": 2, "mismatches": 0, "gene_ids": "ENSG1", "gene_names": "TP53", "gene_types": "protein_coding", "gene_features": "CDS"},
    ]  # fmt: skip
    result = resolve_guide_sequences([SEQ]).results[0]
    assert result.intended_gene_name == "TP53"  # the exact match wins
    assert result.confidence == 0.5
    assert result.alternatives == ["chr2:7676000-7676019(+)"]


def test_truncated_hits_count_as_more(server):
    responses, _ = server
    responses[SEQ] = [
        {
            "truncated": True,
            "gene_ids": "E",
            "gene_names": "G",
            "gene_types": "x",
            "gene_features": "CDS",
        }
    ]
    assert resolve_guide_sequences([SEQ]).results[0].confidence == 0.5


def test_unmapped_and_invalid_are_unresolved(server):
    _, calls = server
    report = resolve_guide_sequences([OTHER, "ACGT", "not a guide"])
    assert calls[0]["sequences"] == [OTHER]  # invalid sequences are not sent
    assert [r.source for r in report.results] == [
        "bowtie_unmapped",
        "bowtie_invalid",
        "bowtie_invalid",
    ]
    assert report.resolved == 0


def test_failed_liftover_is_unresolved(server):
    responses, _ = server
    responses[SEQ] = [
        {"assembly": "GRCh37", "liftover_status": "failed", "latest_chrom": "", "latest_start": None, "latest_end": None, "latest_strand": ""}
    ]  # fmt: skip
    result = resolve_guide_sequences([SEQ], assembly="hg19").results[0]
    assert result.resolved_value is None
    assert result.source == "bowtie_liftover_failed"


def test_trimmed_match_reports_partial_identity(server):
    responses, calls = server
    trimmed = "G" + SEQ[1:]
    responses[trimmed] = [{"status": "mapped_trimmed", "aligned_sequence": SEQ[1:]}]
    result = resolve_guide_sequences([trimmed], trim_appended_g=True).results[0]
    assert calls[0]["trim_appended_g"] is True
    assert result.source == "bowtie_mapped_trimmed"
    assert result.blat_pct_match == 95.0


def test_options_are_validated_before_any_request(server):
    _, calls = server
    with pytest.raises(ValueError, match="Unknown mouse assembly"):
        resolve_guide_sequences([SEQ], organism="mouse", assembly="hg38")
    with pytest.raises(ValueError, match="Unknown organism"):
        resolve_guide_sequences([SEQ], organism="zebrafish")
    with pytest.raises(TypeError, match="does not accept"):
        resolve_guide_sequences([SEQ], min_score=3)
    assert calls == []


def test_batches_keep_query_ids_aligned(server, monkeypatch):
    responses, calls = server
    monkeypatch.setattr(polycomb_plugin, "BATCH_SIZE", 1)
    responses[OTHER] = [
        {
            "gene_ids": "E",
            "gene_names": "OTHERGENE",
            "gene_types": "x",
            "gene_features": "CDS",
        }
    ]
    report = resolve_guide_sequences([SEQ, OTHER])
    assert len(calls) == 2
    assert [r.resolved_value for r in report.results] == [None, "OTHERGENE"]


@pytest.mark.skipif(
    os.environ.get("BOWTIE_LIVE") != "1", reason="set BOWTIE_LIVE=1 to call Modal"
)
def test_live_endpoint():
    report = resolve_guide_sequences([SEQ, "GGCACTGCGGCTGGAGGTGG"], assembly="hg19")
    assert report.total == 2
    for result in report.results:
        print(result)
    assert report.resolved >= 1
