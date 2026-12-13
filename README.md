# metadata-servers
Definitions and code for Modal servers that accelerate data curation tasks

## Bowtie mapping server

Maps short DNA sequences, such as 20-26 bp guide RNAs, to the human or mouse
genome with bowtie 1 and returns a CSV, with the genes at each hit. Exact
matches only by default.

| Organism | Latest build | Previous build (lifted to latest) |
|---|---|---|
| human | GRCh38 (hg38) | GRCh37 (hg19) |
| mouse | GRCm39 (mm39) | GRCm38 (mm10) |

```bash
# Once: build the indexes (~40 min each) and gene annotations (a few minutes)
# into the `bowtie-genomes` Modal Volume. Anything already built is skipped.
uv run modal run --detach -m metadata_servers.bowtie.app::build_all

# Map a file of newline- or comma-separated sequences
uv run modal run -m metadata_servers.bowtie.app::cli \
    --input guides.txt --organism human --assembly hg19 --output hits.csv

# Deploy the web endpoint
uv run modal deploy -m metadata_servers.bowtie.app
```

### Mapping with curl

The endpoint needs a Modal proxy token. Create one with
`uv run modal workspace proxy-tokens create`; the secret is shown only once.

```bash
URL=https://<workspace>--bowtie-mapping-map-sequences.modal.run  # printed by `modal deploy`
export MODAL_KEY=wk-... MODAL_SECRET=ws-...

curl -sS --fail-with-body -L "$URL" \
    -H "Modal-Key: $MODAL_KEY" -H "Modal-Secret: $MODAL_SECRET" \
    --json '{"sequences": "GACCGGAACGATCTCGCGTA,GGCACTGCGGCTGGAGGTGG", "organism": "human", "assembly": "hg19"}'

# Map a file of sequences, using jq to build the request
jq -Rs '{sequences: ., organism: "human", assembly: "hg19"}' guides.txt |
    curl -sS --fail-with-body -L "$URL" \
        -H "Modal-Key: $MODAL_KEY" -H "Modal-Secret: $MODAL_SECRET" \
        --json @- -o hits.csv
```

Keep `-L` and do not add `-X POST`: Modal answers requests that run past 150
seconds with a redirect that has to be followed with GET.

### Options

| Field | Default | Meaning |
|---|---|---|
| `sequences` | required | A string, or a list of strings; split on commas and whitespace |
| `organism` | required | `human` or `mouse` |
| `assembly` | latest | The build the sequences were designed against, GRC or UCSC name |
| `mismatches` | 0 | 0-3; exact matching by default |
| `max_hits` | 100 | Hits reported per sequence |
| `trim_appended_g` | false | Retry a non-matching sequence without its leading G |

### Output

One row per hit, and at least one row per input sequence. Coordinates are
1-based and inclusive. `query_id` is the sequence's position in the input.

`status` is one of:

- `mapped` — the sequence itself matched.
- `mapped_trimmed` — it matched only after its leading G was removed, which
  means that G was not genomic (see below). Only with `trim_appended_g`.
- `unmapped` — no match, as expected for non-targeting controls.
- `invalid` — not 15-100 bases of ACGT.

`aligned_sequence` is what bowtie actually aligned, which differs from
`sequence` only for `mapped_trimmed` rows. `truncated` marks a sequence with
more hits than `max_hits`; a repeat element can match thousands of loci, so
raise `max_hits` if a truncated row matters.

The `latest_*` columns give the position in the organism's latest build, and
`liftover_status` says how it was obtained:

- `lifted` — lifted, and the sequence still matches there.
- `sequence_changed` — the position lifted, but the latest build's sequence at
  that position differs, so the guide may no longer bind it.
- `failed` — the chain file covers the contig but not this position.
- `no_chain` — no chain for this contig at all.
- empty — the sequences already came from the latest build.

### Gene annotation

Each hit is annotated at its `latest_*` position, from the GENCODE release
that matches the latest build's FASTA (the Ensembl gene set). Rows without a
`latest_*` position have no annotation. Lists are joined with `;`.

| Column | Meaning |
|---|---|
| `gene_ids`, `gene_names`, `gene_types` | Genes the hit overlaps, on either strand. Ensembl ids without version |
| `gene_features` | Per gene: `CDS`, `exon` (UTR or non-coding exon) or `intron`, the first that any of the gene's transcripts supports |
| `canonical_exons` | Per gene: the exon number in its Ensembl canonical transcript, empty if the hit is outside that transcript's exons |
| `promoter_gene_ids`, `promoter_gene_names` | Genes with the hit at most 1,000 bases upstream or 500 bases downstream of their TSS, nearest first |
| `nearest_tss_gene_id`, `nearest_tss_gene_name` | The gene with the closest TSS, within 1 Mb |
| `nearest_tss_distance` | Bases from that TSS to the hit: negative upstream of the TSS, positive downstream, 0 on it |

The `gene_*` columns run in parallel: `gene_names` of `WRAP53;TP53` with
`gene_features` of `exon;intron` means an exon of WRAP53 inside an intron of
TP53. A gene's TSS is the start of its Ensembl canonical transcript, so a guide
aimed at an alternative promoter shows up by its distance rather than in the
`promoter_*` columns.

### Notes

- Guide libraries often store a 5' G that the U6 promoter needs but the genome
  does not carry. In a test against a 5,346-guide CRISPRi library, 2,984 of
  5,086 targeting guides did not match as stored, and all 5,086 matched with
  `trim_appended_g`. Trimming costs specificity: a 19-mer is less unique, and
  one of 260 non-targeting controls picked up a hit this way.
- Bowtie 1 finds no gapped or exon-spanning alignments, so unlike BLAT it will
  not map a cDNA sequence across a splice junction.
- GENCODE primary assemblies are used, so alternate haplotypes and patches do
  not produce duplicate hits. GENCODE names scaffolds by accession
  (`GL000192.1`) while UCSC chain files spell the same scaffold
  `chr1_gl000192_random`; the server reconciles the two so scaffold hits lift.

### polycomb backend

`metadata_servers.polycomb_plugin` makes this server the backend for polycomb's
`resolve_guide_sequences`, in place of its built-in BLAT + Ensembl resolver.
Installing this package into the environment that runs polycomb registers it
through the `polycomb.backends` entry point:

```bash
# From the homeobox checkout. `uv run` keeps it; a plain `uv sync` removes it.
uv pip install --python .venv/bin/python -e ~/metadata-servers

export MODAL_KEY=wk-... MODAL_SECRET=ws-...
# Optional: otherwise looked up from the deployed app with Modal credentials
export BOWTIE_MAPPING_URL=https://<workspace>--bowtie-mapping-map-sequences.modal.run
```

```python
from polycomb import resolve_guide_sequences

report = resolve_guide_sequences(guides, organism="human", assembly="hg19",
                                 trim_appended_g=True)
```

Coordinates are reported in the latest build. The intended gene is the
nearest gene whose promoter holds the hit, else the overlapping gene (CDS,
then exon, then intron; protein-coding first). Confidence is divided by the
number of hits. Unmapped, invalid and unliftable guides are unresolved, with
`source` saying why (`bowtie_unmapped`, `bowtie_invalid`,
`bowtie_liftover_failed`, ...).

Tests: `uv sync --extra polycomb && uv run pytest`; add `BOWTIE_LIVE=1` with a
proxy token to call the deployed endpoint.

## Gene and protein reference tables

LanceDB tables that resolve human and mouse gene and protein names offline, in
place of `gget.search` and `gget.info`: exact, case-insensitive matches on
Ensembl gene IDs, symbols and synonyms, and on UniProt accessions, protein
names and gene names. A build reads a few small tables of the Ensembl core
database dumps (no MySQL server) and the reviewed (Swiss-Prot) UniProt entries,
takes about 30 seconds and writes about 70 MB.

| Table | One row per | From |
|---|---|---|
| `ensembl_gene_aliases` | organism, alias, Ensembl gene | Ensembl core: gene stable IDs, display symbols, their synonyms, NCBI gene IDs, chromosome, whether the gene is on the primary assembly |
| `uniprot_protein_aliases` | organism, alias, UniProt accession | UniProt: accession, recommended, alternative and short names, gene names and synonyms. Ensembl: the gene, transcript and protein IDs it maps to the accession |
| `uniprot_proteins` | UniProt accession | UniProt: names and sequence |

Each build is a snapshot named after its sources, such as
`ensembl-116_uniprot-2026_04`. Every table's schema metadata records the
snapshot and its source databases, and every table's version from that build
is tagged with the name, so older snapshots stay readable.

```bash
# Build into a local directory (or any LanceDB URI)
uv run --extra reference-tables python -m metadata_servers.reference_tables.build --db ./reference_db

# Build on Modal into R2, skipped if R2 already holds the latest snapshot
uv run modal run -m metadata_servers.reference_tables.app [--force]

# Deploy the weekly check (Mondays 06:00 UTC)
uv run modal deploy -m metadata_servers.reference_tables.app
```

The Modal app needs a secret named `reference-tables-r2` holding the write
location and credentials:

```bash
uv run modal secret create reference-tables-r2 \
    REFERENCE_DB_URI=s3://<bucket>/<path> \
    REFERENCE_DB_STORAGE_OPTIONS='{"aws_access_key_id": "...", "aws_secret_access_key": "...", "aws_endpoint": "https://<account>.r2.cloudflarestorage.com", "aws_region": "auto"}'
```

### polycomb backends

Installing this package with the `polycomb` extra registers backends for
`resolve_genes` and `resolve_proteins`. They read the tables from the URI in
the environment, not from polycomb's configuration. Use the same variable names
as the Modal secret, with read-only keys:

```bash
export REFERENCE_DB_URI=s3://<bucket>/<path>
export REFERENCE_DB_STORAGE_OPTIONS='{"aws_access_key_id": "...", "aws_secret_access_key": "...", "aws_endpoint": "https://<account>.r2.cloudflarestorage.com", "aws_region": "auto"}'
```

Other organisms go to polycomb's built-in backends. Pass
`snapshot="ensembl-116_uniprot-2026_04"` to pin a resolution to one build.

Among an input's matches, an ID, symbol, accession, recommended protein name or
primary gene name outranks a synonym, alternative or short name. Copies of a
gene on alternate haplotypes and patches give way to its primary assembly copy,
then protein-coding genes and better-annotated UniProt entries come first.
Confidence is 1.0 for a single best match by primary name, 0.9 for a single
best match by synonym, and 0.7 when several targets tie, the others listed in
`alternatives`. Versioned Ensembl IDs (`ENSG00000141510.17`) and UniProt
isoforms (`P04637-2`) resolve to the base ID.
