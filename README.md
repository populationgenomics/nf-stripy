# nf-stripy

A Nextflow port of [cpg-flow-stripy](https://github.com/populationgenomics/cpg-flow-stripy): STRipy STR genotyping
per sequencing group, per-loci-list subset reports, and per dataset an index page and a joint-call VCF. Metamist is
the source of truth for inputs and the record of outputs. Design: `docs/PLAN.html`. Build notes:
`docs/IMPLEMENTATION.md`.

## What a run does

1. Builds a sample sheet from `--cohorts` or `--sgids`: each short-read SG with a CRAM, its latest `stripy` record,
   and what it still needs.
2. Runs STRipy for SGs without a `stripy` record (all SGs with `--rerun_stripy`). Others reuse their JSON.
3. Makes each SG's missing subset reports (report types in scope for its dataset), then registers a new `stripy`
   record holding the full current state: JSON, raw HTML, every report, with per-report meta.
4. Per dataset in the run, over every SG in the dataset with a `stripy` record: a joint-call VCF (`vcf` record,
   meta `vcf_type: joint_call`, `vcf_subtype: stripy`). Skipped when the run
   made no new STRipy JSON for the dataset and its SG set hasn't changed since the last one.

The index page is a separate workflow, `stripy_index.nf`: it overwrites the published pages, which standard access
can't do, so it runs only at the full (or test) access level. Per dataset, over every SG with a `stripy` record, it
overwrites `stripy/<loci_version>/<dataset>_index.html` and `stripy/<dataset>_index.html` in the web bucket, and
registers a `dataset_report` (meta `report_type: index`, `report_subtype: stripy`). It reads only record meta. A
dataset with no reports in scope fails, leaving its published pages as they were.

Outputs go under `stripy/` in each dataset's main and web buckets (`exome/stripy/` for exomes, as cpg-flow-stripy).
No `-analysis` bucket, where cpg-flow-stripy kept its JSONs and logs.

## Loci lists and STRipy settings

These live in production-pipelines-configuration, `config/nf-stripy/params.yaml`: which loci each report type shows
(`loci_lists`), which datasets get each report type (`loci_list_datasets`), `loci_version`, the custom loci BED, and
STRipy's settings. nf-stripy has no defaults for them, so every run is launched with that file as its params file.
Bump `loci_version` when a list changes: existing reports stay, and the index shows newly added loci as missing.

## Launch

With analysis-runner, which supplies `arGuid`:

```bash
analysis-runner seqera \
    --dataset rdnow \
    --access-level test \
    --repository nf-stripy \
    --revision intial-migration \
    --main-script main.nf \
    --params-file params.yaml
```

`params.yaml` is production-pipelines-configuration's `config/nf-stripy/params.yaml`, with the run's inputs added:

```yaml
dataset: rdnow
accessLevel: test
cohorts: COH17314
```

Useful params: `--sgids CPG1,CPG2` instead of `--cohorts`, `--rerun_stripy`, `--register false`,
`--sequencing_type exome`. Defaults and the rest are in `nextflow.config`.

The index pages, after main.nf has registered the records, with the same params file (no inputs needed):

```bash
analysis-runner seqera \
    --dataset rdnow \
    --access-level full \
    --repository nf-stripy \
    --main-script stripy_index.nf \
    --params-file params.yaml
```

It indexes the run's dataset; `index_datasets: [ds1, ds2]` indexes others.

## Images

Both from the images repo:
- `params.stripy_container`, STRipy's image (`images/stripy`, as cpg-flow-stripy): `RUN_STRIPY` and `JOINT_CALL`.
  STRipy with ExpansionHunter, REViewer, samtools, bwa and jq, and the pysam STRipy pins (the joint call indexes
  its VCF with pysam).
- `params.base_container`, `nf_base` (python, metamist, cpg-utils, jinja2, loguru): every other process.

HTML templates live in `assets/templates/` and are staged into the processes that use them.

## Pages

- **Subset reports**: each locus charts the 1000 Genomes distribution from STRipy's catalog as bars, with the
  sample's alleles marked and the normal / intermediate / pathogenic ranges shaded. Reference populations can be
  overlaid as lines: 1000 Genomes (AFR, AMR, EAS, EUR, SAS) solid, gnomAD v3.1.3 (All, AFR, AMR, ASJ, EAS, FIN, MID,
  NFE, SAS) dashed, an ancestry group in both sources in the same colour.
- **Index page**: 25 rows per page; sorting and column filters cover every row. A hidden **Repeat Distribution**
  card charts the dataset's alleles per locus (blurred until clicked), with the same reference population overlays.
  It uses each stripy record's `alleles` meta, so records made before that was added count as without data.
- Population data: `params.stripy_population`, in `gs://cpg-common-main/references/stripy/` beside the gene map,
  with its default in `nextflow.config` next to the stripy image it matches. Built from STRipy's `catalog.json` and gnomAD's `gnomAD_STR_distributions__<date>.json.gz` by
  `scripts/extract_stripy_population.py` (copy in `test/data/` for the tests). Remake it when the STRipy commit in
  the stripy image or the gnomAD release changes.
- Mockups from synthetic data: `uv run python test/html_mockups.py --output /tmp/nf-stripy-mockups`. The browser
  tests (`test/test_html_pages.py`) drive these pages in Google Chrome with Playwright.

## Development

```bash
uv sync
uv run pytest              # script unit tests + nextflow -stub wiring tests (skipped without nextflow)
uv run ruff check . && uv run ruff format --check .
nextflow lint main.nf stripy_index.nf modules nextflow.config conf
```

Offline wiring check by hand: write a sample sheet JSON (see `test/test_nextflow_stub.py`), point
`process.withName:BUILD_SAMPLESHEET.ext.stub_samplesheet` at it in a config file, and run
`nextflow run main.nf -stub -profile test -c that.config -params-file params.json --cohorts COH1 --gene_map <existing file>`,
where `params.json` is `STUB_PARAMS` from `test/test_nextflow_stub.py` (a cut-down stand-in for the production params file).
