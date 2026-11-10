# Scripts

Minimal NERSC submission helpers for v0.6 staging.

## Staging

Preview locally (no writes):

```bash
source activate.sh
python -m qpym2.run.run_create_staging -e local
```

Execute staging:

```bash
python -m qpym2.run.run_create_staging -e local --execute
```

Submit to NERSC (Perlmutter):

```bash
bash scripts/submit_staging.sh
```

Environment variables consumed by `scripts/staging.slurm`:
- `ENVIRONMENT` (default: `nersc`)
- `ANALYSIS` (optional, passed as `-a`)
- `STAGING` (default: `default`)
- `ROLES` (optional, space-separated, e.g. `"bkg_mc data"`)
- `OVERWRITE` (default: `0`; set to `1` to explicitly rebuild existing outputs)

Override sbatch flags:

```bash
bash scripts/submit_staging.sh -- --time=01:00:00 -q debug
```

Legacy scripts are kept separately for reference and are not used by this workflow.
