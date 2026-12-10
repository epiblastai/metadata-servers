# metadata-servers
Definitions and code for Modal servers that accelerate data curation tasks

## Bowtie mapping server

Maps short DNA sequences, such as 20-26 bp guide RNAs, to the human or mouse
genome with bowtie 1 and returns a CSV. Exact matches only by default.

| Organism | Latest build | Previous build (lifted to latest) |
|---|---|---|
| human | GRCh38 (hg38) | GRCh37 (hg19) |
| mouse | GRCm39 (mm39) | GRCm38 (mm10) |

```bash
# Once: build the indexes into the `bowtie-genomes` Modal Volume (~40 min each)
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
URL=https://conradry--bowtie-mapping-map-sequences.us-east.modal.run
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
