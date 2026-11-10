if [[ -n "${NERSC_HOST:-}" ]]; then
    conda activate /global/u2/x/xcorat/Software/conda/v06
else
    export MAMBA_ROOT_PREFIX=/data/cuore/conda
    export XDG_CACHE_HOME=/data/cuore/conda/cache
    eval "$(/data/cuore/bin/micromamba shell hook --shell bash)"
    micromamba activate qpym2
fi
