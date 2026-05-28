# AI-Driven Drug Discovery DAB Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Package notebooks 1.0 / 2.0 / 3.0 of the AI-Driven Drug Discovery accelerator as a Databricks Asset Bundle that deploys a chained Lakeflow Job (download → SDP ETL → GPU classification) to the `fevm-mmt-aws-usw2` workspace under the `mmt_aws_usw2` catalog.

**Architecture:** Add a single `databricks.yml` at the repo root plus two resource files under `resources/` — one Lakeflow Declarative Pipeline (formerly DLT) for notebook 2.0, and one multi-task Job that chains a serverless notebook task, a pipeline task, and a single-node GPU notebook task. Bundle variables (`catalog`, `schema`, `volume`) parameterize the deploy; notebook tasks pass them as `base_parameters` so `utils.setup_uc_paths()` picks them up via widgets. A tiny `utils.py` patch swaps the placeholder catalog default for `mmt_aws_usw2` so interactive runs work too.

**Tech Stack:** Databricks Asset Bundles (CLI v0.299.2), YAML, Lakeflow Declarative Pipelines (serverless + photon), Lakeflow Jobs, DBR 15.4.x-gpu-ml-scala2.12 on a single `g4dn.4xlarge` node.

**Spec:** `docs/superpowers/specs/2026-05-28-ai-drug-discovery-dab-design.md`
**Branch:** `dab-workflow` (already cut from `origin/main`)
**Working dir:** `/Users/ram.goli/ai-driven-drug-discovery/ai-driven-drug-discovery`

**Note on testing approach:** This is a config/IaC project — there is no application code with unit tests. Each task uses `databricks bundle validate -t dev` as the schema-level gate, and the final task runs `databricks bundle deploy -t dev` + `databricks bundle run` as the end-to-end integration test against the live workspace.

---

## File Structure

| Path | Status | Responsibility |
|---|---|---|
| `databricks.yml` | CREATE | Bundle root: name, sync includes, workspace host, variables, dev/prod targets, resource includes |
| `resources/proteindata_etl_pipeline.yml` | CREATE | Lakeflow Declarative Pipeline definition (serverless SDP) wrapping notebook 2.0 |
| `resources/workflow.yml` | CREATE | Multi-task Job `ai_drug_discovery_pipeline` chaining 3 tasks + the GPU job cluster spec |
| `notebooks/utils.py` | MODIFY (1 line) | Patch `CATALOG_NAME` default from `<your_catalog_name>` → `mmt_aws_usw2` |
| `docs/superpowers/plans/2026-05-28-ai-drug-discovery-dab.md` | (this file) | Implementation plan |

No new code is added to notebooks. Bundle deploy copies them as-is into the workspace.

---

## Task 1: Preflight — verify Databricks CLI auth to target workspace

**Files:** none (config check + optional `~/.databrickscfg` edit)

This task ensures the target workspace `fevm-mmt-aws-usw2.cloud.databricks.com` is reachable before we waste cycles on bundle validation. The user already has Databricks CLI v0.299.2 installed but no profile pointing at this workspace.

- [ ] **Step 1: Check whether a profile already exists for the target host**

```bash
databricks auth profiles | grep -i 'fevm-mmt-aws-usw2' || echo "NO MATCHING PROFILE"
```

Expected: either prints a profile row, or prints `NO MATCHING PROFILE`.

- [ ] **Step 2: If no profile, create one via OAuth U2M (interactive login)**

```bash
databricks auth login --host https://fevm-mmt-aws-usw2.cloud.databricks.com --profile fevm-mmt-aws-usw2
```

Expected: opens browser, user signs in, CLI writes the profile to `~/.databrickscfg`. Re-run `databricks auth profiles` and confirm `fevm-mmt-aws-usw2` shows `Valid = YES`.

- [ ] **Step 3: Export the profile for the rest of this plan**

```bash
export DATABRICKS_CONFIG_PROFILE=fevm-mmt-aws-usw2
databricks current-user me | jq -r '.userName, .id'
```

Expected: prints the user's email (likely `ram.goli@databricks.com`) and a numeric ID. If this fails, re-do step 2.

- [ ] **Step 4: Confirm the catalog exists and is writable**

```bash
databricks catalogs get mmt_aws_usw2 | jq -r '.name, .owner'
```

Expected: prints `mmt_aws_usw2` and an owner. If the catalog doesn't exist, stop and surface to the user — the spec assumes it's already provisioned.

No commit for this task — it only validates environment.

---

## Task 2: Scaffold `databricks.yml`

**Files:**
- Create: `databricks.yml`

This is the bundle root. We start with just the bundle + workspace + variables + targets — no resources yet — so we can validate the skeleton in isolation.

- [ ] **Step 1: Write `databricks.yml`**

Create the file with this exact content:

```yaml
# yaml-language-server: $schema=https://raw.githubusercontent.com/databricks/cli/main/bundle/schema/jsonschema.json
bundle:
  name: ai-driven-drug-discovery

include:
  - resources/*.yml

sync:
  include:
    - notebooks/**
    - resources/**

variables:
  catalog:
    description: Unity Catalog to write into.
    default: mmt_aws_usw2
  schema:
    description: Schema for all tables, volumes, and event logs.
    default: ai_driven_drug_discovery
  volume:
    description: Volume for raw FASTA downloads.
    default: protein_seq

workspace:
  host: https://fevm-mmt-aws-usw2.cloud.databricks.com

targets:
  dev:
    mode: development
    default: true
    workspace:
      host: https://fevm-mmt-aws-usw2.cloud.databricks.com

  prod:
    mode: production
    workspace:
      host: https://fevm-mmt-aws-usw2.cloud.databricks.com
      root_path: /Shared/.bundle/${bundle.name}/${bundle.target}
    run_as:
      user_name: ${workspace.current_user.userName}
```

- [ ] **Step 2: Run `databricks bundle validate -t dev`**

```bash
cd /Users/ram.goli/ai-driven-drug-discovery/ai-driven-drug-discovery
databricks bundle validate -t dev
```

Expected: prints `Name: ai-driven-drug-discovery`, `Target: dev`, `Workspace: ... fevm-mmt-aws-usw2 ...`, `Validation OK!`. If you get a warning about `Found no resources`, that's fine — we add them next. Hard errors (schema violations, unknown keys) must be fixed before continuing.

- [ ] **Step 3: Commit**

```bash
git add databricks.yml
git commit -m "$(cat <<'EOF'
feat: scaffold databricks.yml with dev/prod targets

Defines the bundle root with three variables (catalog, schema, volume)
defaulting to mmt_aws_usw2 / ai_driven_drug_discovery / protein_seq, and
two targets pinned to the fevm-mmt-aws-usw2 workspace. Resources are
included from resources/*.yml; sync is scoped to notebooks/ and
resources/ so the rest of the repo (docs, dashboards, assets) doesn't
upload on every deploy.

Co-authored-by: Isaac
EOF
)"
```

Expected: pre-commit hook (secret scan) passes; new commit on `dab-workflow`.

---

## Task 3: Patch `notebooks/utils.py` CATALOG_NAME default

**Files:**
- Modify: `notebooks/utils.py:11`

Single-line change so interactive (widget-less) runs in this workspace work without the placeholder-check raising. The DAB flow still passes catalog via `base_parameters` — this patch is only for ergonomics.

- [ ] **Step 1: Confirm the line still reads exactly as expected**

```bash
sed -n '11p' notebooks/utils.py
```

Expected output exactly:

```
CATALOG_NAME = "<your_catalog_name>"      # TODO: Replace with <your_catalog_name>
```

If the line differs (someone edited it), stop and reconcile before patching.

- [ ] **Step 2: Apply the patch**

Replace the line:

```python
CATALOG_NAME = "<your_catalog_name>"      # TODO: Replace with <your_catalog_name>
```

with:

```python
CATALOG_NAME = "mmt_aws_usw2"             # default for fevm-mmt-aws-usw2 workspace; override via widget/base_parameters
```

Leave the surrounding lines (12-14 — `SCHEMA_NAME`, `VOLUME_NAME`, `ENDPOINT_NAME`) untouched.

- [ ] **Step 3: Verify the placeholder check no longer fires for this default**

```bash
python3 -c "
v = 'mmt_aws_usw2'
assert not (v.startswith('<') and v.endswith('>')), 'still placeholder'
print('OK')
"
```

Expected: `OK`.

- [ ] **Step 4: Commit**

```bash
git add notebooks/utils.py
git commit -m "$(cat <<'EOF'
feat: default CATALOG_NAME to mmt_aws_usw2 for this workspace

Replaces the <your_catalog_name> placeholder in utils.py so interactive
notebook runs in the fevm-mmt-aws-usw2 workspace succeed without first
editing the file or filling in widgets. DAB-deployed runs still pass
catalog_name through base_parameters and are unaffected.

Co-authored-by: Isaac
EOF
)"
```

Expected: clean commit.

---

## Task 4: Add `resources/proteindata_etl_pipeline.yml`

**Files:**
- Create: `resources/proteindata_etl_pipeline.yml`

Lakeflow Declarative Pipeline wrapping notebook 2.0. Serverless + photon. The `mode: development` on the dev target automatically sets `development: true` on the pipeline — we do not set it explicitly here so prod gets `false`.

- [ ] **Step 1: Write `resources/proteindata_etl_pipeline.yml`**

```yaml
resources:
  pipelines:
    proteindata_etl:
      name: proteindata_etl
      catalog: ${var.catalog}
      schema: ${var.schema}
      serverless: true
      photon: true
      channel: CURRENT
      libraries:
        - notebook:
            path: ../notebooks/2.0_ProteinData_ETL
      event_log:
        catalog: ${var.catalog}
        schema: ${var.schema}
        name: proteindata_etl_event_log
```

- [ ] **Step 2: Validate the bundle picks up the pipeline**

```bash
databricks bundle validate -t dev
```

Expected: `Validation OK!`. Run:

```bash
databricks bundle validate -t dev -o json | jq -r '.resources.pipelines | keys[]'
```

Expected output:

```
proteindata_etl
```

If the pipeline doesn't appear, the include glob in `databricks.yml` isn't matching — fix that first.

- [ ] **Step 3: Confirm dev-mode resource prefixing kicks in**

```bash
databricks bundle validate -t dev -o json | jq -r '.resources.pipelines.proteindata_etl.name'
```

Expected: a username-prefixed name like `[dev ram_goli] proteindata_etl` (dev mode auto-prefixes). If you see plain `proteindata_etl`, `mode: development` isn't taking effect on the dev target — re-check `databricks.yml`.

- [ ] **Step 4: Commit**

```bash
git add resources/proteindata_etl_pipeline.yml
git commit -m "$(cat <<'EOF'
feat: add Lakeflow Declarative Pipeline for proteindata ETL

Wraps notebooks/2.0_ProteinData_ETL.ipynb as a serverless + photon
pipeline writing into ${var.catalog}.${var.schema}. Event log goes
to a sibling table for post-hoc debugging. The pipeline's
development flag is driven by the bundle target's mode (dev=true,
prod=false), so it isn't set explicitly here.

Co-authored-by: Isaac
EOF
)"
```

Expected: clean commit.

---

## Task 5: Add `resources/workflow.yml`

**Files:**
- Create: `resources/workflow.yml`

Three-task Job. Task 1 (serverless notebook) → Task 2 (pipeline reference) → Task 3 (notebook on a `g4dn.4xlarge` single-node GPU cluster).

- [ ] **Step 1: Write `resources/workflow.yml`**

```yaml
resources:
  jobs:
    ai_drug_discovery_pipeline:
      name: ai_drug_discovery_pipeline
      max_concurrent_runs: 1
      timeout_seconds: 14400
      tags:
        project: ai-driven-drug-discovery
        removeAfter: "2026-12-31"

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

      tasks:
        - task_key: download_fasta
          notebook_task:
            notebook_path: ../notebooks/1.0_Download_UNIPROT_fasta
            base_parameters:
              catalog_name: ${var.catalog}
              schema_name: ${var.schema}
              volume_name: ${var.volume}

        - task_key: etl_pipeline
          depends_on:
            - task_key: download_fasta
          pipeline_task:
            pipeline_id: ${resources.pipelines.proteindata_etl.id}

        - task_key: classify_proteins
          depends_on:
            - task_key: etl_pipeline
          job_cluster_key: gpu_single_node
          notebook_task:
            notebook_path: ../notebooks/3.0_TransformerCNN_Protein_Classification
            base_parameters:
              catalog_name: ${var.catalog}
              schema_name: ${var.schema}
              volume_name: ${var.volume}
```

- [ ] **Step 2: Validate**

```bash
databricks bundle validate -t dev
```

Expected: `Validation OK!`.

- [ ] **Step 3: Inspect the resolved job to make sure references wired up**

```bash
databricks bundle validate -t dev -o json | jq '
  .resources.jobs.ai_drug_discovery_pipeline |
  {
    name,
    tasks: [.tasks[] | {task_key, depends_on, type: (
      if .notebook_task then "notebook"
      elif .pipeline_task then "pipeline"
      else "other" end),
      notebook_path: .notebook_task.notebook_path,
      pipeline_id: .pipeline_task.pipeline_id,
      cluster: .job_cluster_key }]
  }'
```

Expected:
- `name` starts with `[dev <username>]`
- 3 tasks in order: `download_fasta` (notebook, no cluster), `etl_pipeline` (pipeline, `pipeline_id` resolved to a non-null `${...}` substitution form or `null` — DAB substitutes the real id at deploy time), `classify_proteins` (notebook on `gpu_single_node`).

If the `pipeline_id` field shows literally `${resources.pipelines.proteindata_etl.id}` and not `null`, that's also fine — substitution happens at deploy time.

- [ ] **Step 4: Commit**

```bash
git add resources/workflow.yml
git commit -m "$(cat <<'EOF'
feat: add Lakeflow Job chaining download, SDP, and GPU classification

Three-task job: 1) notebooks/1.0 downloads UniProt FASTA to the UC
volume on serverless, 2) the proteindata_etl pipeline runs the SDP
ETL, 3) notebooks/3.0 runs the Transformer+CNN classifier on a single
g4dn.4xlarge node with the 15.4 GPU-ML runtime. Catalog/schema/volume
flow through to the notebook widgets via base_parameters; the
pipeline picks them up from bundle variables directly.

Co-authored-by: Isaac
EOF
)"
```

Expected: clean commit.

---

## Task 6: End-to-end smoke test against the dev target

**Files:** none (workspace deploy)

This is the integration test. We deploy the bundle and run the job to confirm everything chains end-to-end.

- [ ] **Step 1: Re-export the profile (in case shell is fresh)**

```bash
export DATABRICKS_CONFIG_PROFILE=fevm-mmt-aws-usw2
cd /Users/ram.goli/ai-driven-drug-discovery/ai-driven-drug-discovery
```

- [ ] **Step 2: Deploy to dev**

```bash
databricks bundle deploy -t dev
```

Expected: prints `Uploading bundle files to ...`, `Deploying resources...`, `Updating deployment state...`, ends with no error. The bundle root in the workspace will be at `/Workspace/Users/<your-email>/.bundle/ai-driven-drug-discovery/dev/`.

If you see an error about `Schema ai_driven_drug_discovery already exists` or similar — that's actually fine for repeat runs, but a `permission denied` on the catalog means Task 1 step 4 lied and you need to fix grants.

- [ ] **Step 3: List the deployed resources**

```bash
databricks bundle summary -t dev
```

Expected: shows the job (`[dev <user>] ai_drug_discovery_pipeline`) and pipeline (`[dev <user>] proteindata_etl`) with workspace URLs.

- [ ] **Step 4: Trigger the job**

```bash
databricks bundle run ai_drug_discovery_pipeline -t dev
```

Expected: blocks and streams status. The run goes Pending → Running for task 1 → Running for task 2 (pipeline update) → Running for task 3 (GPU cluster startup ~3-6 min, then notebook) → Succeeded. Total runtime expected ~15-25 minutes depending on GPU cluster spin-up and pipeline volume.

If task 3 fails on cluster acquisition (e.g., `InstanceUnavailable` for `g4dn.4xlarge`), retry — `g4dn` capacity in `us-west-2` is usually fine but transient stockouts happen.

- [ ] **Step 5: Verify outputs in Unity Catalog**

```bash
databricks fs ls dbfs:/Volumes/mmt_aws_usw2/ai_driven_drug_discovery/protein_seq | head -20
```

Expected: lists at least one `.fasta` (or `.fasta.gz`) file from the UniProt download.

```bash
databricks tables list --catalog-name mmt_aws_usw2 --schema-name ai_driven_drug_discovery -o json | jq -r '.[].full_name' | sort
```

Expected: includes the SDP output tables defined by notebook 2.0 (bronze/silver/gold protein tables — exact names depend on the notebook) and the `proteindata_etl_event_log` table. If notebook 3.0 writes a predictions table, it appears here too.

- [ ] **Step 6: Note the run URL for the record**

```bash
databricks bundle summary -t dev -o json | jq -r '.resources.jobs.ai_drug_discovery_pipeline.url'
```

Copy the URL — the user will want it for sharing.

No commit for this task — workspace state isn't tracked in git.

---

## Task 7: Push the branch and surface the diff

**Files:** none (git push only)

- [ ] **Step 1: Confirm the local history is clean**

```bash
git status
git log --oneline origin/main..HEAD
```

Expected from `git log`: 4 commits on `dab-workflow` above `main` — the spec commit from earlier plus the four commits from Tasks 2-5 of this plan. `git status` should show a clean working tree.

- [ ] **Step 2: Push the branch (no PR — user decides whether to open one upstream)**

```bash
git push -u origin dab-workflow
```

Expected: branch is pushed. Output includes a hint URL for opening a PR against `databricks-industry-solutions/ai-driven-drug-discovery:main`.

Stop here. Whether to open a PR against the upstream industry-solutions repo is a separate decision (it's a public repo and would need Databricks-side review).

---

## Verification checklist

After all tasks complete, the user should be able to:

- [ ] `databricks bundle validate -t dev` → `Validation OK!`
- [ ] `databricks bundle validate -t prod` → `Validation OK!`
- [ ] `databricks bundle deploy -t dev` succeeds
- [ ] `databricks bundle run ai_drug_discovery_pipeline -t dev` succeeds end-to-end
- [ ] Output tables exist under `mmt_aws_usw2.ai_driven_drug_discovery.*`
- [ ] Branch `dab-workflow` is pushed to `origin`
