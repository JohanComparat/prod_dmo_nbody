# Bootstrap of the dahu site (GRICAD, Gold 5318Y nodes of 48 cores and 256 GB): what a job needs before Python runs.
# Every other default is in prod_dmo_nbody/site.py.  The conda env is dev, built from the lock of ~/software/dev_env
# (dev-full needs local checkouts that dahu lacks, and this package uses none of its extras); this package runs from
# its deployed copy (PYTHONPATH, jobs/_env.sh).
: "${PDN_CONDA:=$HOME/miniforge3}"
: "${PDN_ENV:=dev}"
# Two analysis ranks per node: each holds about 70 GiB at NG_MAX = 1024 (R27), and a node has 256 GB.
: "${PDN_ANALYSIS_RANKS:=2}"
: "${PDN_ANALYSIS_RANKS_PER_NODE:=2}"
export PDN_CONDA PDN_ENV PDN_ANALYSIS_RANKS PDN_ANALYSIS_RANKS_PER_NODE
