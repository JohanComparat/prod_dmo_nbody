# Bootstrap of the kraken-gpu site: what a job needs before Python runs.  Every other default is in
# prod_dmo_nbody/site.py.  The conda env is dev-full, built from ~/software/dev_env on this frontend
# (~/software/build_devfull.sh); this package runs from its deployed copy (PYTHONPATH, jobs/_env.sh).
: "${PDN_CONDA:=$HOME/miniforge3}"
: "${PDN_ENV:=dev-full}"
export PDN_CONDA PDN_ENV
