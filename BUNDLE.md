# Running this accelerator as a Databricks Asset Bundle

The notebooks `1.0_Download_UNIPROT_fasta`, `2.0_ProteinData_ETL`, and `3.0_TransformerCNN_Protein_Classification` are packaged as a [Databricks Asset Bundle](https://docs.databricks.com/en/dev-tools/bundles/index.html) (DAB) so they can be deployed and run end-to-end with a single command.

The bundle creates:

- A shared all-purpose single-node compute cluster (`g4dn.xlarge`, 30-min auto-terminate, under the workspace's cluster policy)
- A Lakeflow Declarative Pipeline (serverless + photon) wrapping `2.0_ProteinData_ETL`
- A Lakeflow Job `ai_drug_discovery_pipeline` that chains the three notebooks: download → SDP ETL → GPU classification

## Prerequisites

- [Databricks CLI](https://docs.databricks.com/en/dev-tools/cli/install.html) v0.220+ (tested with v0.299.2)
- A Databricks workspace with Unity Catalog enabled
- A Unity Catalog catalog you can write to (default: `mmt_aws_usw2`)
- A cluster policy that permits single-node all-purpose clusters on `g4dn.xlarge` (or update the bundle variables — see below)
- `jq` if you want to use the verification one-liners further down

## Quick start

```bash
# 1. Authenticate to your workspace
databricks auth login --host https://<your-workspace>.cloud.databricks.com --profile <profile-name>
export DATABRICKS_CONFIG_PROFILE=<profile-name>

# 2. From this repo root
cd ai-driven-drug-discovery

# 3. Validate, deploy, run
databricks bundle validate -t dev
databricks bundle deploy -t dev
databricks bundle run ai_drug_discovery_pipeline -t dev
```

End-to-end runtime: ~5 minutes when the shared cluster is warm, ~15-20 minutes on a cold start.

## Bundle variables

All variables are defined in [`databricks.yml`](./databricks.yml). Override per deploy with `--var "name=value"`, or edit the defaults to fork the bundle for a different workspace.

| Variable | Default | What it does |
|---|---|---|
| `catalog` | `mmt_aws_usw2` | UC catalog where tables, volume, and event log are created. Also flows into the SDP `configuration:` as `bundle.catalog`, which the notebook reads via `spark.conf.get(...)`. |
| `schema` | `ai_driven_drug_discovery` | UC schema. |
| `volume` | `protein_seq` | UC volume that stores the downloaded FASTA file. |
| `cluster_policy_id` | `000760D953920638` | Workspace cluster policy applied to the shared compute cluster. **Workspace-specific** — replace when forking. |

`workspace.host` in `databricks.yml` is also workspace-specific; edit it for any new workspace.

## Targets

- **`dev`** (default) — `mode: development`, auto-prefixes deployed resources with your username (e.g. `[dev ram_goli] ai_drug_discovery_pipeline`) and runs the SDP with `development: true`.
- **`prod`** — `mode: production`, no name prefixing, `run_as: ${workspace.current_user.userName}`, root path under `/Shared/.bundle/...`.

To deploy to a different catalog without editing the file:

```bash
databricks bundle deploy -t dev --var "catalog=my_catalog,schema=my_schema,volume=my_volume"
```

## What gets created in the workspace

After a successful deploy + run:

- **Volume:** `${catalog}.${schema}.${volume}/uniprot_sprot.fasta`
- **Tables in `${catalog}.${schema}`:**
  - `bronze_protein` — raw FASTA records (SDP bronze)
  - `silver_protein` — parsed fields (SDP silver)
  - `enriched_protein` — enriched with molecular weight (SDP gold)
  - `proteinclassification_tiny` — Transformer/CNN classification outputs
  - `tiny_sample_data` — classification working table
  - `proteindata_etl_event_log` — pipeline event log
- **Cluster:** `[dev <user>] ai_drug_discovery_shared` (auto-terminates after 30 min)
- **Pipeline:** `[dev <user>] proteindata_etl`
- **Job:** `[dev <user>] ai_drug_discovery_pipeline`

## Verify

```bash
# FASTA landed
databricks fs ls dbfs:/Volumes/${catalog}/${schema}/${volume}

# Tables exist
databricks tables list ${catalog} ${schema} -o json | jq -r '.[].full_name' | sort

# Latest job run URL
databricks bundle summary -t dev -o json | jq -r '.resources.jobs.ai_drug_discovery_pipeline.url'
```

## Tear down

```bash
databricks bundle destroy -t dev
```

This removes the job, pipeline, and shared cluster. Volume and tables are **not** dropped — those are data, removed manually if you want:

```bash
databricks sql-warehouses execute --warehouse-id <id> --query "DROP SCHEMA IF EXISTS ${catalog}.${schema} CASCADE"
```

## Notes on workspace-specific behavior

The defaults target the `fevm-mmt-aws-usw2` workspace, which has:

- A `Personal Compute` cluster policy that pins `cluster_type=all-purpose` and only allows `i3.*` / `g4dn.xlarge` nodes — so the bundle uses an all-purpose cluster (not a job cluster) and `g4dn.xlarge` for the GPU step.
- No default serverless base environment configured for notebook tasks — so the download task does **not** run serverless; it shares the all-purpose GPU cluster with the classification task.
- A metastore without a default storage location — so `utils.py` pre-checks `SHOW CATALOGS / SCHEMAS / VOLUMES` before issuing `CREATE ... IF NOT EXISTS` (the bare `IF NOT EXISTS` form still validates default storage and fails).

If you fork this for a workspace without these constraints, you can remove the `policy_id` and pre-check logic and switch the download task back to serverless. For workspaces with **stricter** policies, you may need to swap the node type and runtime.
