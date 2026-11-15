# Product files

Every output of a run leaves one HDF5 file, `$PDN_DATA/runs/<id>/products/out_<NNN>.h5`, in place of its particles.
This page gives the layout of the file, the groups it holds and how to read it.

## Layout

The root group carries `format` (`prod_dmo_nbody.products/1`), `run_id`, `output`, `a`, `z`, `code_version` and `suite_sha256`.
Each product is a group; a `{mdef}` in its name is one of vir, 200m, 200c and 500c, and the group then carries a `mass_definition` attribute equal to it.
Every dataset carries `units` and `description` attributes.
The file is written to a temporary name and renamed once complete, so a file under its final name is always whole, and the writer refuses a group that departs from its schema: a missing dataset or attribute, a wrong unit, shape or dtype, or a non-finite value where none is allowed.
`prod_dmo_nbody.io.store.check` lists the departures of an existing file.

## Groups

```{include} _generated/products_schema.md
```

The spectra are measured on cloud-in-cell meshes, interlaced and divided by the window, over foldings 1, 4 and 16 of the box; each fold contributes the shells up to half its Nyquist frequency.
They are not corrected for shot noise; `spectra/mm` carries $V/N_{\rm p}$ as `shot_noise`, and the halo spectra carry the value of each mass bin.
The halo mass function counts the distinct haloes in bins of 0.1 dex, with the Poisson error.

## Reading a file

The files need only h5py:

```python
import h5py

with h5py.File("out_131.h5") as f:
    k = f["spectra/mm/k"][:]
    pk = f["spectra/mm/pk"][:]
    dn = f["hmf/200m/dndlnm"][:]
    print(f["hmf/200m/dndlnm"].attrs["units"], f.attrs["z"])
```

`prod_dmo_nbody.io.store.read` returns the attributes and the groups with their units.
