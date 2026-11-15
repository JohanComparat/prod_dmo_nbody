# Bootstrap of the kraken-cpu site: what a job needs before Python runs.  Every other default is in
# prod_dmo_nbody/site.py.  The conda env is built by jobs/build_env.sh on this frontend.
: "${PDN_CONDA:=$HOME/miniforge3}"
: "${PDN_ENV:=pdn}"
export PDN_CONDA PDN_ENV
