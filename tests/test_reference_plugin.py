import pytest

pytest.importorskip("polycomb")

from polycomb.resolvers.backends import get_backend
from polycomb.types import ResolutionReport

from metadata_servers.reference_tables import build, plugin


@pytest.fixture
def reference_db(tmp_path, make_snapshot, monkeypatch):
    """A reference DB holding the fixture snapshot, set in the environment."""
    uri = str(tmp_path / "db")
    build.write(build.connect(uri), make_snapshot(), log=lambda _: None)
    monkeypatch.setenv(plugin.URI_VAR, uri)
    monkeypatch.delenv(plugin.STORAGE_OPTIONS_VAR, raising=False)
    return uri


def resolve_gene(value, **kwargs):
    return plugin.resolve_genes([value], **kwargs).results[0]


def resolve_protein(value, **kwargs):
    return plugin.resolve_proteins([value], **kwargs).results[0]


def test_missing_uri_is_an_error(monkeypatch):
    monkeypatch.delenv(plugin.URI_VAR, raising=False)
    with pytest.raises(RuntimeError, match=plugin.URI_VAR):
        resolve_gene("TP53", organism="human")


def test_backends_are_registered():
    assert get_backend("resolve_genes").resolve is plugin.resolve_genes
    assert get_backend("resolve_proteins").resolve is plugin.resolve_proteins


def test_symbol(reference_db):
    r = resolve_gene("tp53")
    assert (r.resolved_value, r.symbol, r.ncbi_gene_id) == (
        "ENSG00000141510",
        "TP53",
        7157,
    )
    assert (r.confidence, r.source, r.alternatives) == (1.0, "ensembl:symbol", [])
    assert r.organism == "human"


def test_synonym_prefers_primary_assembly(reference_db):
    r = resolve_gene("OCT4", organism="Homo sapiens")
    assert r.resolved_value == "ENSG00000204531"
    # The alternate haplotype's copy is not a rival.
    assert (r.confidence, r.source, r.alternatives) == (0.9, "ensembl:synonym", [])


def test_tie_prefers_protein_coding(reference_db):
    r = resolve_gene("SHARED")
    assert r.resolved_value == "ENSG00000000007"
    assert (r.confidence, r.alternatives) == (0.7, ["ENSG00000000006"])


def test_ensembl_ids(reference_db):
    assert resolve_gene("ENSG00000141510.17").resolved_value == "ENSG00000141510"
    # An alternate haplotype gene resolves by its own ID.
    assert resolve_gene("ENSG00000233911").resolved_value == "ENSG00000233911"
    assert resolve_gene("ENSG00000141510", input_type="symbol").resolved_value is None
    assert resolve_gene("TP53", input_type="ensembl_id").resolved_value is None


def test_report_counts(reference_db):
    report = plugin.resolve_genes(["TP53", "SHARED", "nope", ""])
    assert isinstance(report, ResolutionReport)
    assert (report.total, report.resolved, report.unresolved, report.ambiguous) == (
        4,
        2,
        2,
        1,
    )
    assert [r.input_value for r in report.results] == ["TP53", "SHARED", "nope", ""]


def test_proteins(reference_db):
    r = resolve_protein("TP53")
    assert (r.resolved_value, r.protein_name, r.gene_name) == (
        "P04637",
        "Cellular tumor antigen p53",
        "TP53",
    )
    assert (r.sequence, r.sequence_length, r.confidence) == ("MEEPQ", 5, 1.0)
    assert resolve_protein("P04637-2").resolved_value == "P04637"
    assert resolve_protein("ENSP00000269305.4").resolved_value == "P04637"
    assert resolve_protein("p53").source == "uniprot:gene_synonym"
    assert resolve_protein("H4C2").resolved_value == "P62805"


def test_protein_input_types(reference_db):
    assert resolve_protein("P04637", input_type="name").resolved_value is None
    assert resolve_protein("TP53", input_type="accession").resolved_value is None
    assert (
        resolve_protein("ENSG00000141510", input_type="accession").resolved_value
        == "P04637"
    )


def test_protein_tie_prefers_annotation_score(reference_db):
    r = resolve_protein("shared protein")
    assert (r.resolved_value, r.confidence, r.alternatives) == (
        "P04637",
        0.7,
        ["A0A000"],
    )


def test_snapshot_pins_every_table(tmp_path, make_snapshot, reference_db):
    newer = make_snapshot(ensembl_release=117, drop_genes=["ENSG00000000007"])
    build.write(build.connect(reference_db), newer, log=lambda _: None)

    r = resolve_gene("SHARED")
    assert (r.resolved_value, r.confidence) == ("ENSG00000000006", 0.9)
    pinned = resolve_gene("SHARED", snapshot="ensembl-116_uniprot-2026_04")
    assert (pinned.resolved_value, pinned.confidence) == ("ENSG00000000007", 0.7)
    assert (
        resolve_protein("TP53", snapshot="ensembl-116_uniprot-2026_04").sequence
        == "MEEPQ"
    )


def test_other_organisms_use_the_builtin_backend(monkeypatch):
    calls = []

    class Builtin:
        def resolve(self, values, **kwargs):
            calls.append((values, kwargs))
            return "builtin report"

    monkeypatch.setattr(plugin, "get_builtin", lambda tool: Builtin())
    assert plugin.resolve_genes(["sox2"], organism="zebrafish") == "builtin report"
    assert calls == [(["sox2"], {"organism": "zebrafish", "input_type": "auto"})]
