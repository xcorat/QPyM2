# Scripts

Minimal NERSC submission helpers for v0.6 staging.

## Initialize a data directory

Create a data directory with only the selected config files and an empty
`studies/` folder. The environment's data root is set to the new directory;
relative raw-input/JAGS paths retain their original environment-root location.
Output folders such as `staging/`, `fits/`, and `fit_data/` are created by the
run scripts when needed.

```bash
bash scripts/setup_data_dir.sh -e nersc -a base /path/to/m2-data
cd /path/to/m2-data
python -m qpym2.run.run_create_staging -e nersc -a base
```

Options `-e/--environment`, `-a/--analysis`, `-s/--staging`, and
`-p/--execution-profile` select config tiers. The data directory positional argument is
required; pass `.` explicitly to initialize the current directory. Existing
matching files are left untouched unless `--force` is supplied. Use
`--with-examples` to copy the repository's example `study.yaml` files into
`studies/`.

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
