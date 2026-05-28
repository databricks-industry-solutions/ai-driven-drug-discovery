# AI-Driven Drug Discovery — Databricks Asset Bundle Design

**Date:** 2026-05-28
**Author:** ram.goli@databricks.com
**Status:** Implemented (with deviations — see "Post-implementation deviations" at end)
**Repo:** databricks-industry-solutions/ai-driven-drug-discovery
**Branch:** `dab-workflow` (cut from `origin/main`)
**Target workspace:** `https://fevm-mmt-aws-usw2.cloud.databricks.com`
**Target catalog:** `mmt_aws_usw2`
**Green E2E baseline:** Job run `1100884372481330` (with `configuration:`-block refactor; all 3 tasks SUCCESS). Prior baseline `85802858698410` (4 min, with hardcoded `catalog_name` in notebook 2.0) is superseded.

## Goal

Package the first three notebooks of the AI-Driven Drug Discovery solution accelerator as a Databricks Asset Bundle (DAB) and orchestrate them as a chained Lakeflow Job:

1. `notebooks/1.0_Download_UNIPROT_fasta.ipynb` — downloads UniProt FASTA to a UC Volume
2. `notebooks/2.0_ProteinData_ETL.ipynb` — Lakeflow Declarative Pipeline (serverless SDP) that cleans and enriches the raw FASTA into Delta tables
3. `notebooks/3.0_TransformerCNN_Protein_Classification.ipynb` — Transformer + CNN classifier; runs on a single-node GPU cluster

Out of scope for v1: notebooks 4.0 (UDF), 5.0 (external endpoint), 2.1 (optional non-pipeline path), dashboards.

## Constraints and inputs

- The repo is already cloned at `/Users/ram.goli/ai-driven-drug-discovery/ai-driven-drug-discovery/`.
- `notebooks/utils.py` exposes four config constants (`CATALOG_NAME`, `SCHEMA_NAME`, `VOLUME_NAME`, `ENDPOINT_NAME`) and a `setup_uc_paths(...)` helper that reads from notebook widgets and falls back to those constants. Notebook tasks in a job can populate those widgets via `base_parameters`.
- `notebooks/proteindata_ETL.yaml` and `notebooks/resources_info.txt` already sketch the desired SDP pipeline (serverless, photon, schema `ai_driven_drug_discovery`) and recommend `g4dn.4xlarge` for the GPU step.
- The target workspace is in AWS `us-west-2`; `g4dn` instances are available there.

## File layout (additions only)

```
ai-driven-drug-discovery/
├── databricks.yml                                  # NEW
├── resources/                                      # NEW
│   ├── proteindata_etl_pipeline.yml                # NEW — SDP/DLT pipeline
│   └── workflow.yml                                # NEW — 3-task chained job
├── notebooks/
│   ├── 1.0_Download_UNIPROT_fasta.ipynb            # unchanged
│   ├── 2.0_ProteinData_ETL.ipynb                   # unchanged
│   ├── 3.0_TransformerCNN_Protein_Classification.ipynb  # unchanged
│   └── utils.py                                    # patched: CATALOG_NAME default
└── docs/superpowers/specs/
    └── 2026-05-28-ai-drug-discovery-dab-design.md  # this spec
```

## Components

### 1. `databricks.yml`

- `bundle.name: ai-driven-drug-discovery`
- `sync.include`: `notebooks/**`, `resources/**` (avoids syncing the rest of the repo)
- `workspace.host: https://fevm-mmt-aws-usw2.cloud.databricks.com`
- `variables`:
  - `catalog` (default `mmt_aws_usw2`)
  - `schema` (default `ai_driven_drug_discovery`)
  - `volume` (default `protein_seq`)
- `targets`:
  - `dev` (default): `mode: development` (auto-prefixes resource names with the deploying user's short name and forces SDP `development: true`).
  - `prod`: `mode: production`, root_path under `/Shared/.bundle/...`, no user prefixing.
- `include: ["resources/*.yml"]`

### 2. `resources/proteindata_etl_pipeline.yml`

Lakeflow Declarative Pipeline (the artifact formerly known as DLT):

- `name: proteindata_etl`
- `serverless: true`
- `photon: true`
- `catalog: ${var.catalog}`
- `schema: ${var.schema}` (table publishing target)
- `libraries`:
  - `notebook.path: ../notebooks/2.0_ProteinData_ETL` (relative; DAB resolves to workspace path on deploy)
- `event_log`:
  - `catalog: ${var.catalog}`, `schema: ${var.schema}`, `name: proteindata_etl_event_log`
- `channel: CURRENT`
- No `budget_policy_id` (the upstream yaml has a placeholder ID that would fail validation; can be added per-deploy by the operator).
- In `dev` target the DAB `mode: development` automatically sets `development: true`; `prod` target leaves it false.

### 3. `resources/workflow.yml`

Lakeflow Job `ai_drug_discovery_pipeline` with three sequential tasks:

| # | Task key | Type | Source | Compute | base_parameters |
|---|---|---|---|---|---|
| 1 | `download_fasta` | notebook_task | `../notebooks/1.0_Download_UNIPROT_fasta` | serverless (no cluster) | `catalog_name`, `schema_name`, `volume_name` |
| 2 | `etl_pipeline` | pipeline_task | reference to `proteindata_etl` resource | (serverless, baked into pipeline) | n/a — pipeline reads `${var.catalog}`/`${var.schema}` |
| 3 | `classify_proteins` | notebook_task | `../notebooks/3.0_TransformerCNN_Protein_Classification` | `job_cluster_key: gpu_single_node` | `catalog_name`, `schema_name`, `volume_name` |

Dependencies:

- `etl_pipeline` `depends_on: [download_fasta]`
- `classify_proteins` `depends_on: [etl_pipeline]`

Job cluster `gpu_single_node`:

```yaml
job_clusters:
  - job_cluster_key: gpu_single_node
    new_cluster:
      spark_version: 15.4.x-gpu-ml-scala2.12
      node_type_id: g4dn.4xlarge
      num_workers: 0
      data_security_mode: SINGLE_USER
      aws_attributes:
        availability: ON_DEMAND
        zone_id: auto
      spark_conf:
        spark.databricks.cluster.profile: singleNode
        spark.master: "local[*]"
      custom_tags:
        ResourceClass: SingleNode
        removeAfter: "2026-12-31"
```

Job-level fields:

- `max_concurrent_runs: 1`
- `timeout_seconds: 14400` (4h ceiling so a stuck GPU run can't bleed budget)
- No schedule (on-demand). A `trigger.periodic` block can be added later.
- No email notifications in v1.

### 4. `notebooks/utils.py` patch

Single-line change so that interactive runs work against this workspace without manual edits:

```diff
- CATALOG_NAME = "<your_catalog_name>"
+ CATALOG_NAME = "mmt_aws_usw2"
```

The DAB-deployed flow does not depend on this default — each notebook task receives `catalog_name`/`schema_name`/`volume_name` via `base_parameters`, which `setup_uc_paths()` reads as widgets. The patch only makes the notebooks runnable interactively in this workspace.

## Data flow

```
[Task 1: download_fasta]               serverless
        │
        ▼
/Volumes/${catalog}/${schema}/${volume}/  ← raw .fasta files
        │
        ▼
[Task 2: etl_pipeline (SDP)]           serverless SDP
        │
        ▼
${catalog}.${schema}.{bronze, silver, gold tables}  ← cleaned + enriched
        │
        ▼
[Task 3: classify_proteins]            g4dn.4xlarge (GPU)
        │
        ▼
${catalog}.${schema}.<predictions table>
```

## Error handling

- **Bundle validation**: `databricks bundle validate -t <target>` runs in CI-equivalent local check before deploy.
- **Task chaining**: each task's default `depends_on` semantics — downstream tasks are skipped if an upstream task fails. No retries in v1 (notebooks are not idempotent across all cells).
- **GPU job cluster**: `SINGLE_USER` data security mode; `removeAfter` tag ensures sweepers can clean up if cluster is leaked.
- **Pipeline event log**: written to `${catalog}.${schema}.proteindata_etl_event_log` for post-hoc debugging.

## Testing

Manual smoke test against the dev target:

1. `databricks bundle validate -t dev` — schema/syntax check.
2. `databricks bundle deploy -t dev` — push notebooks + job + pipeline into the workspace.
3. `databricks bundle run ai_drug_discovery_pipeline -t dev` — execute end-to-end.
4. Verify in workspace:
   - Volume `mmt_aws_usw2.ai_driven_drug_discovery.protein_seq` contains FASTA files.
   - Pipeline run is green; output tables exist under `mmt_aws_usw2.ai_driven_drug_discovery.*`.
   - Classification predictions table is populated.
5. `databricks bundle destroy -t dev` to tear down.

(Automated unit tests are not in scope for v1 — the notebooks themselves are the contract.)

## Deploy & run reference commands

```bash
cd /Users/ram.goli/ai-driven-drug-discovery/ai-driven-drug-discovery

# Validate
databricks bundle validate -t dev

# Deploy to dev (user-prefixed resources)
databricks bundle deploy -t dev

# Run end-to-end
databricks bundle run ai_drug_discovery_pipeline -t dev

# Optional: override catalog/schema/volume per deploy
databricks bundle deploy -t dev --var="catalog=mmt_aws_usw2,schema=ram_aidd,volume=protein_seq"

# Promote to prod
databricks bundle deploy -t prod
databricks bundle run ai_drug_discovery_pipeline -t prod
```

## Open items deferred past v1

- Notifications (email / Slack) on job failure.
- Budget policy ID — operator can patch in per workspace via bundle variable.
- Notebooks 4.0 and 5.0 (UDF + external endpoint) — can be appended as additional job tasks once the external `az_openai_gpt4o` endpoint exists.
- Scheduled trigger.
- CI: `databricks bundle validate` in GitHub Actions on PRs.

## Post-implementation deviations

The original design assumed an unconstrained workspace. The actual deploy to `fevm-mmt-aws-usw2` forced three architectural changes which are now reflected in the code but not in the section bodies above:

1. **No job clusters; single shared all-purpose cluster instead.** The workspace's only cluster policy ("Personal Compute", `policy_id 000760D953920638`) fixes `cluster_type` to `all-purpose` and rejects job clusters with `PERMISSION_DENIED`. Replaced the planned `gpu_single_node` job cluster with a `resources.clusters.shared_compute` resource referenced from both notebook tasks via `existing_cluster_id`. The cluster auto-terminates after 30 minutes.

2. **GPU node downgraded `g4dn.4xlarge` → `g4dn.xlarge`.** The policy's `node_type_id` allowlist only includes `i3.*` and `g4dn.xlarge`. The Transformer+CNN classification in notebook 3.0 still fits comfortably on a single T4 (16GB GPU mem).

3. **Task 1 (`download_fasta`) is NOT on serverless.** The workspace's default serverless base environment is broken (`Workspace base environment dbe_... not found`) and notebook tasks can't override it. Task 1 runs on the same shared all-purpose cluster as task 3. Task 2 (the SDP pipeline) is unaffected — it uses its own serverless SDP compute.

Additional in-flight fixes captured in the git history:

- `notebooks/utils.py` now pre-checks via `SHOW CATALOGS / SCHEMAS / VOLUMES` before `CREATE ... IF NOT EXISTS`, because the metastore has no default storage and the bare `CREATE` errors even when the resource already exists.
- `notebooks/2.0_ProteinData_ETL.ipynb` originally had `catalog_name` commented out as a placeholder. First fix hardcoded `mmt_aws_usw2` (5 retry-failures cleared). Final fix threaded bundle variables into the SDP via a `configuration:` block on `resources/proteindata_etl_pipeline.yml` (keys `bundle.catalog`, `bundle.schema`, `bundle.volume`) and rewrote cell 6 to read them with `spark.conf.get(...)` — no workspace-specific constants left in the notebook.

### Workspace-specific values to update when forking

A user forking this DAB to a different workspace needs to update these three values:

| Where | What |
|---|---|
| `databricks.yml` `workspace.host` | New workspace URL |
| `databricks.yml` `variables.catalog.default` | New catalog name (also flows into the SDP `configuration:` block automatically) |
| `databricks.yml` `variables.cluster_policy_id.default` | New cluster policy ID (or pass via `--var`) |

`notebooks/utils.py` `CATALOG_NAME` is also workspace-specific but only affects interactive (non-bundle) runs; the bundle path overrides via `base_parameters`.
