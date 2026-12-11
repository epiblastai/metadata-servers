"""Modal app that maps short DNA sequences (e.g. guide RNAs) to a genome.

Build the indexes and gene annotations once:
    modal run -m metadata_servers.bowtie.app::build_all
Map sequences from the command line:
    modal run -m metadata_servers.bowtie.app::cli --input guides.txt --organism human
Deploy the web endpoint:
    modal deploy -m metadata_servers.bowtie.app
"""

import gzip
import json
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

import modal

from .annotation import Annotation, Feature, annotate, read_gtf, to_lines
from .assemblies import ASSEMBLIES, LATEST, resolve_assembly
from .mapping import (
    Hit,
    alias_map,
    build_rows,
    is_valid,
    lift_hit,
    parse_bowtie_output,
    to_csv,
)
from .mapping import parse_sequences as _parse_sequences

app = modal.App("bowtie-mapping")

GENOMES = Path("/genomes")
# Any Volume file counts as missing until this marker, written last, exists.
DONE = "done.json"
# Kept apart from the indexes so that either can be rebuilt without the other.
ANNOTATIONS = GENOMES / "annotation"
MAPPING_CPUS = 4
MAX_SEQUENCES = 200_000
MAX_HITS_LIMIT = 10_000

volume = modal.Volume.from_name("bowtie-genomes", create_if_missing=True, version=2)

image = (
    modal.Image.debian_slim(python_version="3.13")
    .apt_install("bowtie", "curl", "ca-certificates")
    .uv_pip_install("fastapi[standard]", "pyliftover==0.4.1", "pysam>=0.23,<0.24")
)


def _download(url: str, dest: Path) -> None:
    # EBI's server regularly refuses connections, hence the patient retries.
    subprocess.run(
        ["curl", "-fsSL", "--connect-timeout", "20", "--retry", "20",
         "--retry-delay", "5", "--retry-all-errors", "-o", str(dest), url],
        check=True,
    )  # fmt: skip


@app.function(
    image=image,
    volumes={str(GENOMES): volume},
    cpu=16,
    memory=32 * 1024,
    timeout=4 * 60 * 60,
)
def build_index(assembly: str, force: bool = False) -> str:
    """Download a genome and write its bowtie index and FASTA to the Volume."""
    import pysam

    spec = ASSEMBLIES[assembly]
    out = GENOMES / assembly
    if (out / DONE).exists() and not force:
        return f"{assembly}: already built"
    if out.exists():
        shutil.rmtree(out)
        volume.commit()

    started = time.time()
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        gz = work / "genome.fa.gz"
        _download(spec.fasta_url, gz)
        fasta = work / "genome.fa"
        with fasta.open("wb") as f:
            subprocess.run(["gzip", "-dc", str(gz)], stdout=f, check=True)
        gz.unlink()
        pysam.faidx(str(fasta))
        if spec.chain_url:
            _download(spec.chain_url, work / "to_latest.chain.gz")
        subprocess.run(
            ["bowtie-build", "--threads", "16", "--quiet", str(fasta),
             str(work / "index")],
            check=True,
        )  # fmt: skip
        out.mkdir(parents=True)
        for path in work.iterdir():
            shutil.copyfile(path, out / path.name)
    volume.commit()
    info = {
        "assembly": assembly,
        "fasta_url": spec.fasta_url,
        "chain_url": spec.chain_url,
        "seconds": round(time.time() - started),
    }
    (out / DONE).write_text(json.dumps(info))
    volume.commit()
    return f"{assembly}: built in {info['seconds']}s"


@app.function(
    image=image,
    volumes={str(GENOMES): volume},
    memory=8 * 1024,
    timeout=60 * 60,
)
def build_annotation(assembly: str, force: bool = False) -> str:
    """Download a GTF and write tabix-indexed gene tables to the Volume."""
    import pysam

    spec = ASSEMBLIES[assembly]
    assert spec.gtf_url is not None
    out = ANNOTATIONS / assembly
    if (out / DONE).exists() and not force:
        return f"{assembly} annotation: already built"
    if out.exists():
        shutil.rmtree(out)
        volume.commit()

    started = time.time()
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        gz = work / "annotation.gtf.gz"
        _download(spec.gtf_url, gz)
        with gzip.open(gz, "rt") as f:
            tables = dict(zip(("features", "tss"), read_gtf(f), strict=True))
        gz.unlink()
        for name, rows in tables.items():
            bed = work / f"{name}.bed"
            with bed.open("w") as f:
                f.writelines(to_lines(rows))
            # Compresses to .bed.gz, removes the original and writes a .tbi.
            pysam.tabix_index(str(bed), preset="bed", force=True)
        out.mkdir(parents=True)
        for path in work.iterdir():
            shutil.copyfile(path, out / path.name)
    volume.commit()
    info = {
        "assembly": assembly,
        "gtf_url": spec.gtf_url,
        "rows": {name: len(rows) for name, rows in tables.items()},
        "seconds": round(time.time() - started),
    }
    (out / DONE).write_text(json.dumps(info))
    volume.commit()
    return f"{assembly} annotation: built in {info['seconds']}s"


@app.cls(
    image=image,
    volumes={str(GENOMES): volume.with_mount_options(read_only=True)},
    cpu=MAPPING_CPUS,
    memory=12 * 1024,
    timeout=20 * 60,
    scaledown_window=5 * 60,
    # Requests for the same assembly queue rather than start another machine,
    # which would have to copy the index again.
    max_containers=1,
)
class Mapper:
    """Maps against one assembly; Modal runs one container per assembly."""

    assembly: str = modal.parameter()

    @modal.enter()
    def load(self) -> None:
        import pysam
        from pyliftover import LiftOver

        spec = ASSEMBLIES[self.assembly]
        self.latest = LATEST[spec.organism]
        for name in {self.assembly, self.latest}:
            if not (GENOMES / name / DONE).exists():
                raise RuntimeError(f"No index for {name}: run build_all first")
        annotation = ANNOTATIONS / self.latest
        if not (annotation / DONE).exists():
            raise RuntimeError(f"No annotation for {self.latest}: run build_all first")

        source = GENOMES / self.assembly
        # bowtie memory-maps the index, which wants a local disk. The .rev files
        # are only needed when allowing mismatches, but are copied regardless.
        self.index_dir = Path(tempfile.mkdtemp())
        for path in source.glob("index.*"):
            shutil.copyfile(path, self.index_dir / path.name)
        # The gene tables are small, and local reads keep lookups fast.
        self.tables = {}
        for name in ("features", "tss"):
            for suffix in (".bed.gz", ".bed.gz.tbi"):
                shutil.copyfile(
                    annotation / (name + suffix), self.index_dir / (name + suffix)
                )
            self.tables[name] = pysam.TabixFile(
                str(self.index_dir / f"{name}.bed.gz"), parser=pysam.asTuple()
            )

        self.liftover = self.latest_fasta = None
        self.to_chain: dict[str, str] = {}
        self.from_chain: dict[str, str] = {}
        if spec.chain_url:
            self.liftover = LiftOver(str(source / "to_latest.chain.gz"))
            self.latest_fasta = pysam.FastaFile(
                str(GENOMES / self.latest / "genome.fa")
            )
            # GENCODE and UCSC spell scaffolds differently, so reconcile the
            # names on both sides of the chain file.
            chain_names = list(getattr(self.liftover.chain_file, "chain_index", {}))
            if chain_names:
                source_names = [
                    line.split("\t", 1)[0]
                    for line in (source / "genome.fa.fai").read_text().splitlines()
                ]
                self.to_chain = alias_map(source_names, chain_names)
                self.from_chain = alias_map(chain_names, self.latest_fasta.references)

    def _convert(self, chrom: str, position: int):
        """Lift one coordinate, translating contig names on the way in and out."""
        assert self.liftover is not None
        lifted = self.liftover.convert_coordinate(
            self.to_chain.get(chrom, chrom), position
        )
        if not lifted:
            return lifted
        return [
            (self.from_chain.get(c, c), p, strand, score)
            for c, p, strand, score in lifted
        ]

    def _fetch(self, chrom: str, start: int, end: int) -> str | None:
        assert self.latest_fasta is not None
        if chrom not in self.latest_fasta.references:
            return None
        return self.latest_fasta.fetch(chrom, start, end)

    def _lookup(self, table: str, chrom: str, start: int, end: int) -> list[Feature]:
        tabix = self.tables[table]
        # Scaffolds without any gene are absent from the table.
        if chrom not in tabix.contigs:
            return []
        return [Feature.from_fields(row) for row in tabix.fetch(chrom, start, end)]

    def _annotate(self, hit: Hit) -> Annotation:
        return annotate(
            hit.chrom,
            hit.start,
            hit.end,
            lambda *region: self._lookup("features", *region),
            lambda *region: self._lookup("tss", *region),
        )

    def _run_bowtie(
        self, queries: dict[int, str], mismatches: int, max_hits: int
    ) -> dict[int, list[Hit]]:
        if not queries:
            return {}
        with tempfile.TemporaryDirectory() as tmp:
            query = Path(tmp) / "query.fa"
            query.write_text("".join(f">{i}\n{s}\n" for i, s in queries.items()))
            cmd = ["bowtie", "-v", str(mismatches), "-k", str(max_hits + 1),
                   "-p", str(MAPPING_CPUS), "--mm", "-f",
                   "-x", str(self.index_dir / "index"), str(query)]  # fmt: skip
            if mismatches:
                # Report the closest matches first, in case hits are capped.
                cmd.insert(1, "--best")
            result = subprocess.run(cmd, check=False, capture_output=True, text=True)
        if result.returncode:
            raise RuntimeError(f"bowtie failed: {result.stderr}")
        return parse_bowtie_output(result.stdout)

    @modal.method()
    def map(
        self,
        sequences: list[str],
        mismatches: int,
        max_hits: int,
        trim_appended_g: bool = False,
    ) -> str:
        queries = {i: s for i, s in enumerate(sequences) if is_valid(s)}
        hits = self._run_bowtie(queries, mismatches, max_hits)
        trimmed: set[int] = set()
        if trim_appended_g:
            # Libraries often store a 5' G that the vector adds for U6
            # transcription but that the genome does not carry, so retry what
            # did not match without it.
            retry = {
                i: s[1:]
                for i, s in queries.items()
                if i not in hits and s.startswith("G") and is_valid(s[1:])
            }
            more = self._run_bowtie(retry, mismatches, max_hits)
            hits.update(more)
            trimmed = set(more)

        lift = None
        if self.liftover is not None:

            def lift(hit, sequence):
                return lift_hit(hit, sequence, self._convert, self._fetch)

        rows = build_rows(
            sequences,
            hits,
            self.assembly,
            self.latest,
            max_hits,
            lift,
            trimmed,
            self._annotate,
        )
        return to_csv(rows)


def run_mapping(
    sequences: str | list[str],
    organism: str,
    assembly: str | None = None,
    mismatches: int = 0,
    max_hits: int = 100,
    trim_appended_g: bool = False,
) -> str:
    """Validate a request, run it remotely and return CSV text."""
    spec = resolve_assembly(organism, assembly)
    parsed = _parse_sequences(sequences)
    if not parsed:
        raise ValueError("No sequences given")
    if len(parsed) > MAX_SEQUENCES:
        raise ValueError(f"At most {MAX_SEQUENCES} sequences per request")
    if not 0 <= mismatches <= 3:
        raise ValueError("mismatches must be between 0 and 3")
    if not 1 <= max_hits <= MAX_HITS_LIMIT:
        raise ValueError(f"max_hits must be between 1 and {MAX_HITS_LIMIT}")
    return Mapper(assembly=spec.name).map.remote(
        parsed, mismatches, max_hits, trim_appended_g
    )


# Requests mostly just wait for Mapper, so many can share a container.
@app.function(image=image, timeout=20 * 60)
@modal.concurrent(max_inputs=20)
@modal.fastapi_endpoint(method="POST", requires_proxy_auth=True)
def map_sequences(body: dict):
    """POST {"sequences", "organism", "assembly"?, "mismatches"?, "max_hits"?}."""
    from fastapi import HTTPException, Response

    allowed = {"sequences", "organism", "assembly", "mismatches", "max_hits",
               "trim_appended_g"}  # fmt: skip
    if unknown := set(body) - allowed:
        raise HTTPException(422, f"Unknown fields: {sorted(unknown)}")
    sequences = body.get("sequences")
    if not (
        isinstance(sequences, str)
        or (isinstance(sequences, list) and all(isinstance(s, str) for s in sequences))
    ):
        raise HTTPException(422, "sequences must be a string or a list of strings")
    for key, kind in [("organism", str), ("assembly", str), ("mismatches", int),
                      ("max_hits", int), ("trim_appended_g", bool)]:  # fmt: skip
        if body.get(key) is None:
            body.pop(key, None)
        elif type(body[key]) is not kind:
            raise HTTPException(422, f"{key} must be of type {kind.__name__}")
    if "organism" not in body:
        raise HTTPException(422, "organism is required")
    try:
        csv_text = run_mapping(**body)
    except ValueError as e:
        raise HTTPException(422, str(e)) from e
    return Response(csv_text, media_type="text/csv")


@app.local_entrypoint()
def build_all(force: bool = False):
    # The annotations take a few minutes, so they go first.
    annotated = [(name, force) for name, spec in ASSEMBLIES.items() if spec.gtf_url]
    for message in build_annotation.starmap(annotated, order_outputs=False):
        print(message)
    args = [(name, force) for name in ASSEMBLIES]
    for message in build_index.starmap(args, order_outputs=False):
        print(message)


@app.local_entrypoint()
def cli(
    input: str,
    organism: str,
    assembly: str = "",
    mismatches: int = 0,
    max_hits: int = 100,
    trim_appended_g: bool = False,
    output: str = "",
):
    csv_text = run_mapping(
        Path(input).read_text(),
        organism,
        assembly or None,
        mismatches,
        max_hits,
        trim_appended_g,
    )
    if output:
        Path(output).write_text(csv_text)
    else:
        print(csv_text, end="")
