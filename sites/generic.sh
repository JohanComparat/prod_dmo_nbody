# Bootstrap of a generic site (another laptop or cluster): PDN_CONDA, PDN_ENV and PDN_DATA must be set,
# in the environment or in sites/site.local.sh.
: "${PDN_CONDA:?generic site: set PDN_CONDA in sites/site.local.sh}"
: "${PDN_ENV:?generic site: set PDN_ENV in sites/site.local.sh}"
export PDN_CONDA PDN_ENV
