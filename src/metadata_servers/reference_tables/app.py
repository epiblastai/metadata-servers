"""Modal app that keeps the gene and protein reference tables up to date.

Every Monday it checks the latest Ensembl and UniProt releases and, if the
reference DB does not hold that snapshot yet, builds the tables and writes them.

Needs a Modal secret named ``reference-tables-r2`` with:

- ``REFERENCE_DB_URI``: where to write, e.g. ``s3://<bucket>/reference_db``.
- ``REFERENCE_DB_STORAGE_OPTIONS``: JSON object-store options with write
  access. The polycomb backends read the same two variables, with read-only keys.

Build now (skipped if already up to date, unless --force):
    modal run -m metadata_servers.reference_tables.app [--force] [--ensembl-release 116]
Deploy the weekly schedule:
    modal deploy -m metadata_servers.reference_tables.app
"""

import json
import os

import modal

app = modal.App("reference-tables")

image = modal.Image.debian_slim(python_version="3.13").uv_pip_install(
    "lancedb==0.42.1", "polars==2.2.0", "pyarrow==26.0.1", "requests==2.34.2"
)

secret = modal.Secret.from_name(
    "reference-tables-r2",
    required_keys=["REFERENCE_DB_URI", "REFERENCE_DB_STORAGE_OPTIONS"],
)


@app.function(
    image=image,
    secrets=[secret],
    cpu=2,
    memory=8 * 1024,
    timeout=60 * 60,
    schedule=modal.Cron("0 6 * * 1"),
    # One writer at a time: LanceDB on S3-compatible stores has no commit lock.
    max_containers=1,
    retries=modal.Retries(max_retries=2, initial_delay=60.0),
)
def update(force: bool = False, ensembl_release: int | None = None) -> str:
    from .build import update as update_tables

    return update_tables(
        os.environ["REFERENCE_DB_URI"],
        json.loads(os.environ["REFERENCE_DB_STORAGE_OPTIONS"]),
        ensembl_release=ensembl_release,
        force=force,
    )


@app.local_entrypoint()
def main(force: bool = False, ensembl_release: int = 0) -> None:
    print(update.remote(force=force, ensembl_release=ensembl_release or None))
