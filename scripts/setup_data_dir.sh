#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage: setup_data_dir.sh [-e ENV] [-a ANALYSIS] [-s STAGING] [-p EXECUTION_PROFILE]
                        [--with-examples] [--force] <data_dir>

Create a QPyM2 data directory with the selected config tiers and an empty
studies/ directory. Output directories are left for the run scripts to create.

Options:
  -e, --environment NAME  Environment config (default: local)
  -a, --analysis NAME     Analysis config (default: base)
  -s, --staging NAME      Staging config (default: default)
  -p, --execution-profile NAME  Execution profile (default: nominal)
      --with-examples     Copy example study.yaml files into studies/
  -f, --force             Replace matching config/example files
  -h, --help              Show this help and available config names

The data directory argument is required. Use "." explicitly to target the
current directory.
EOF
  printf '\nAvailable selections:\n'
  for tier in environments staging analysis execution_profiles; do
    printf '  %-12s' "$tier:"
    for path in "$REPO_ROOT/config/$tier"/*.yaml; do
      [[ -f "$path" ]] && printf ' %s' "$(basename "$path" .yaml)"
    done
    printf '\n'
  done
}

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
environment=local
analysis=base
staging=default
execution_profile=nominal
with_examples=0
force=0

while (($#)); do
  case "$1" in
    -e|--environment)
      (($# >= 2)) || { usage >&2; exit 2; }
      environment=$2
      shift 2
      ;;
    -a|--analysis)
      (($# >= 2)) || { usage >&2; exit 2; }
      analysis=$2
      shift 2
      ;;
    -s|--staging)
      (($# >= 2)) || { usage >&2; exit 2; }
      staging=$2
      shift 2
      ;;
    -p|--execution-profile)
      (($# >= 2)) || { usage >&2; exit 2; }
      execution_profile=$2
      shift 2
      ;;
    --with-examples)
      with_examples=1
      shift
      ;;
    -f|--force)
      force=1
      shift
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    --)
      shift
      break
      ;;
    -*)
      printf 'Unknown option: %s\n' "$1" >&2
      usage >&2
      exit 2
      ;;
    *)
      break
      ;;
  esac
done

if (($# != 1)); then
  printf 'Exactly one data directory argument is required.\n' >&2
  usage >&2
  exit 2
fi

data_dir=$1
for selection in "$environment" "$analysis" "$staging" "$execution_profile"; do
  if [[ ! "$selection" =~ ^[A-Za-z0-9_-]+$ ]]; then
    printf 'Invalid config selection: %s\n' "$selection" >&2
    exit 2
  fi
done

config_sources=(
  "$REPO_ROOT/config/config.yaml"
  "$REPO_ROOT/config/environments/base.yaml"
  "$REPO_ROOT/config/environments/$environment.yaml"
  "$REPO_ROOT/config/staging/$staging.yaml"
  "$REPO_ROOT/config/analysis/$analysis.yaml"
  "$REPO_ROOT/config/execution_profiles/$execution_profile.yaml"
)
for source in "${config_sources[@]}"; do
  if [[ ! -f "$source" ]]; then
    printf 'Config file not found: %s\n' "$source" >&2
    exit 2
  fi
done

source_data_root="$(python3 - "$REPO_ROOT/config/environments/$environment.yaml" <<'PY'
import ast
import re
import sys
from pathlib import Path

path = Path(sys.argv[1])
for line in path.read_text().splitlines():
    match = re.match(r"^  data_root:\s*(.*?)\s*(?:#.*)?$", line)
    if not match:
        continue
    value = match.group(1)
    if value.startswith(("'", '"')):
        value = ast.literal_eval(value)
    if not value or value in ("null", "~"):
        break
    root = Path(value).expanduser()
    if not root.is_absolute():
        break
    print(root.resolve())
    sys.exit(0)
raise SystemExit(f"{path} must define an absolute infrastructure.data_root")
PY
)"

mkdir -p "$data_dir"
data_dir_abs="$(cd "$data_dir" && pwd -P)"
target_config="$data_dir_abs/config"
target_files=(
  "$target_config/config.yaml"
  "$target_config/environments/base.yaml"
  "$target_config/environments/$environment.yaml"
  "$target_config/staging/$staging.yaml"
  "$target_config/analysis/$analysis.yaml"
  "$target_config/execution_profiles/$execution_profile.yaml"
)

if ((with_examples)); then
  shopt -s nullglob
  for study_file in "$REPO_ROOT"/studies/*/study.yaml; do
    target_files+=("$data_dir_abs/studies/$(basename "$(dirname "$study_file")")/study.yaml")
  done
  shopt -u nullglob
fi

if ((!force)); then
  for target in "${target_files[@]}"; do
    if [[ -e "$target" ]]; then
      printf 'Target already exists: %s (use --force to replace matching files)\n' "$target" >&2
      exit 1
    fi
  done
fi

mkdir -p \
  "$target_config/environments" \
  "$target_config/staging" \
  "$target_config/analysis" \
  "$target_config/execution_profiles" \
  "$data_dir_abs/studies"

cp "$REPO_ROOT/config/config.yaml" "$target_config/config.yaml"
cp "$REPO_ROOT/config/environments/base.yaml" "$target_config/environments/base.yaml"
cp "$REPO_ROOT/config/environments/$environment.yaml" "$target_config/environments/$environment.yaml"
cp "$REPO_ROOT/config/staging/$staging.yaml" "$target_config/staging/$staging.yaml"
cp "$REPO_ROOT/config/analysis/$analysis.yaml" "$target_config/analysis/$analysis.yaml"
cp "$REPO_ROOT/config/execution_profiles/$execution_profile.yaml" \
  "$target_config/execution_profiles/$execution_profile.yaml"

python3 - "$REPO_ROOT" "$target_config" "$data_dir_abs" "$environment" "$source_data_root" <<'PY'
import ast
import json
import re
import sys
from pathlib import Path

config_dir = Path(sys.argv[2])
new_data_root = Path(sys.argv[3])
environment = sys.argv[4]
source_data_root = Path(sys.argv[5])


def scalar_value(raw):
    raw = raw.strip()
    if raw.startswith(("'", '"')):
        return ast.literal_eval(raw)
    return raw.split("#", 1)[0].strip()


def rewrite_environment(path, set_data_root=False):
    lines = path.read_text().splitlines()
    in_data_files = False
    for index, line in enumerate(lines):
        if re.match(r"^  data_files:", line):
            in_data_files = True
        elif in_data_files and line and not line.startswith((" ", "#")):
            in_data_files = False

        match = re.match(r"^(  data_root:\s*)(.*?)(\s+#.*)?$", line)
        if set_data_root and match:
            suffix = match.group(3) or ""
            lines[index] = f"{match.group(1)}{json.dumps(str(new_data_root))}{suffix}"
            continue

        match = re.match(r"^(  cuore_data_root:\s*)(.*?)(\s+#.*)?$", line)
        if set_data_root and match:
            value = scalar_value(match.group(2))
            if not value or value in ("null", "~"):
                value = str(source_data_root)
            else:
                root = Path(value).expanduser()
                if not root.is_absolute():
                    value = str((source_data_root / root).resolve())
            lines[index] = f"{match.group(1)}{json.dumps(value)}{match.group(3) or ''}"
            continue

        if in_data_files:
            match = re.match(
                r"^(    (?:jags_output|bkg_syst_corrmat|lss_data_path|results_raw):\s*)"
                r"(.*?)(\s+#.*)?$",
                line,
            )
            if match:
                value = scalar_value(match.group(1 + 1))
                if value and value not in ("null", "~") and "${" not in value:
                    input_path = Path(value).expanduser()
                    if not input_path.is_absolute():
                        absolute = (source_data_root / input_path).resolve()
                        lines[index] = (
                            f"{match.group(1)}{json.dumps(str(absolute))}"
                            f"{match.group(3) or ''}"
                        )

    path.write_text("\n".join(lines) + "\n")


rewrite_environment(config_dir / "environments" / "base.yaml")
rewrite_environment(config_dir / "environments" / f"{environment}.yaml", set_data_root=True)
PY

config_tmp="$(mktemp "$target_config/.config.yaml.XXXXXX")"
sed -E \
  -e "s/^([[:space:]]*-[[:space:]]*environments:).*/\\1 $environment/" \
  -e "s/^([[:space:]]*-[[:space:]]*staging:).*/\\1 $staging/" \
  -e "s/^([[:space:]]*-[[:space:]]*analysis:).*/\\1 $analysis/" \
  -e "s/^([[:space:]]*-[[:space:]]*execution_profiles:).*/\\1 $execution_profile/" \
  "$REPO_ROOT/config/config.yaml" > "$config_tmp"
mv "$config_tmp" "$target_config/config.yaml"

if ((with_examples)); then
  for study_file in "$REPO_ROOT"/studies/*/study.yaml; do
    [[ -f "$study_file" ]] || continue
    study_name="$(basename "$(dirname "$study_file")")"
    mkdir -p "$data_dir_abs/studies/$study_name"
    cp "$study_file" "$data_dir_abs/studies/$study_name/study.yaml"
  done
fi

printf 'Initialized QPyM2 data directory: %s\n' "$data_dir_abs"
printf 'Selected config: environment=%s staging=%s analysis=%s execution_profile=%s\n' \
  "$environment" "$staging" "$analysis" "$execution_profile"
printf 'Run scripts from this directory to use its config: cd %q\n' "$data_dir_abs"
