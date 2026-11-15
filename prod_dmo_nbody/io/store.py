"""The product store: one HDF5 file per output, written atomically and validated against its schemas.

A product file holds the root attributes of :data:`~prod_dmo_nbody.io.schema.ROOT_ATTRS` and groups
such as ``spectra/mm`` or ``hmf/200m``.
Every dataset carries the attributes ``units`` and ``description``; every group, the attributes its
schema lists.
:func:`write` validates every group before anything is written, and writes through a temporary file
renamed at the end (:func:`~prod_dmo_nbody.io.atomic.atomic_path`).
:func:`read` returns the same structure, so that ``write(path, *read(path))`` reproduces a file.

A file can be read without this package::

    import h5py
    with h5py.File("out_131.h5") as f:
        k, pk = f["spectra/mm/k"][:], f["spectra/mm/pk"][:]
        units = f["spectra/mm/pk"].attrs["units"]
"""

from dataclasses import dataclass, field

import h5py
import numpy as np

from prod_dmo_nbody.io import schema
from prod_dmo_nbody.io.atomic import atomic_path


@dataclass(frozen=True)
class Column:
    """One dataset: its values, unit and a one-line description."""

    data: np.ndarray
    units: str
    description: str = ""


@dataclass
class Group:
    """One group of a product file: its path, datasets and attributes."""

    path: str
    data: dict
    attrs: dict = field(default_factory=dict)

    def problems(self):
        """Return the list of schema problems of the group (empty if it follows its schema)."""
        return schema.validate(self.path, {k: (c.data, c.units) for k, c in self.data.items()}, self.attrs)


def _attr(value):
    if isinstance(value, (list, tuple)):
        return np.asarray(value)
    return value


def write(path, attrs, groups):
    """Write a product file atomically and return its path; raise SchemaError listing every problem first.

    Parameters
    ----------
    path : str or pathlib.Path
        Target file.
    attrs : dict
        Root attributes; ``format`` is set to :data:`~prod_dmo_nbody.io.schema.FORMAT` if absent.
    groups : iterable of Group
        The groups, each validated against its schema.
    """
    attrs = {"format": schema.FORMAT, **attrs}
    groups = list(groups)
    problems = schema.validate_root(attrs)
    seen = set()
    for g in groups:
        if g.path in seen:
            problems.append(f"{g.path}: written twice")
        seen.add(g.path)
        problems += g.problems()
    if problems:
        raise schema.SchemaError("; ".join(problems))
    with atomic_path(path) as tmp:
        with h5py.File(tmp, "w") as f:
            for k, v in attrs.items():
                f.attrs[k] = _attr(v)
            for g in groups:
                grp = f.create_group(g.path)
                for k, v in g.attrs.items():
                    grp.attrs[k] = _attr(v)
                for name, col in g.data.items():
                    ds = grp.create_dataset(name, data=np.asarray(col.data))
                    ds.attrs["units"] = col.units
                    ds.attrs["description"] = col.description
    return path


def _decode(v):
    if isinstance(v, bytes):
        return v.decode()
    if isinstance(v, np.generic):
        return v.item()
    return v


def read(path):
    """Return the root attributes and the list of groups of a product file written by :func:`write`."""
    groups = []
    with h5py.File(path, "r") as f:
        attrs = {k: _decode(v) for k, v in f.attrs.items()}

        def visit(name, obj):
            if isinstance(obj, h5py.Group) and any(isinstance(x, h5py.Dataset) for x in obj.values()):
                data = {k: Column(d[()], _decode(d.attrs["units"]), _decode(d.attrs["description"]))
                        for k, d in obj.items() if isinstance(d, h5py.Dataset)}
                groups.append(Group(name, data, {k: _decode(v) for k, v in obj.attrs.items()}))

        f.visititems(visit)
    return attrs, groups


def check(path):
    """Return the list of schema problems of an existing product file (empty if it is valid)."""
    attrs, groups = read(path)
    problems = schema.validate_root(attrs)
    for g in groups:
        try:
            problems += g.problems()
        except schema.SchemaError as e:
            problems.append(str(e))
    return problems
