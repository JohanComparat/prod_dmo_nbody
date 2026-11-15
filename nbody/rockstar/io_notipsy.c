/* Replaces io/io_tipsy.c and io/io_nchilada.c of rockstar-galaxies, which need
   SunRPC (absent from the dev env).  We read GADGET-4 HDF5 only (FILE_FORMAT
   = "AREPO"); these loaders stop with a message if they are ever selected. */
#include <stdio.h>
#include <stdlib.h>
#include <inttypes.h>
#include "particle.h"

int64_t NCHILADA_SWAP = 0;
int64_t NCHILADA_ID_BYTES = 4;

void load_particles_tipsy(char *filename, struct particle **p, int64_t *num_p) {
  fprintf(stderr, "[Error] TIPSY input is compiled out of this build (%s).\n", filename);
  exit(1);
}

void load_particles_nchilada(char *filename, struct particle **p, int64_t *num_p) {
  fprintf(stderr, "[Error] N-Chilada input is compiled out of this build (%s).\n", filename);
  exit(1);
}
