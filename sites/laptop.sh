# Bootstrap of the laptop site: what a job needs before Python runs.  Every other default is in
# prod_dmo_nbody/site.py.  A value already set (environment or sites/site.local.sh) wins.
: "${PDN_CONDA:=$HOME/software/miniforge3}"
: "${PDN_ENV:=dev}"
export PDN_CONDA PDN_ENV
