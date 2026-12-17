"""CSV/JSON handoff schemas, writers and validators (PLAN-REPORT section 4).

All inter-stage tables are declared exactly once here.  Writers validate
rows before writing; readers validate the header and every row, so a
malformed handoff fails loudly at the stage boundary (DECISIONS D-10:
CSV/JSON handoffs + provenance JSON written last; no filename-encoded
data).

References: Koseki et al. 2025 (JCIM 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (CSBJ 21:2950,
doi:10.1016/j.csbj.2023.05.009).  Clean-room implementation; no AGPL
source text copied.  Deviations: 3.5 A radii (D-4); exposure
approximation; WHAM-weighted-mean aggregation replacing max-over-runs;
LOWESS is M2-only (n/a here).
"""

import csv
import os

import numpy as np

# name -> (required fields, optional fields, per-field type)
# Types: "int", "float", "str", "bool" (true/false/1/0).
SCHEMAS = {
    "hotspots": {
        "required": ["spot_id", "n_voxels", "probe_types",
                     "patch_n_residues", "centroid_x", "centroid_y",
                     "centroid_z"],
        "optional": [],
        "types": {"spot_id": "int", "n_voxels": "int",
                  "probe_types": "str", "patch_n_residues": "int",
                  "centroid_x": "float", "centroid_y": "float",
                  "centroid_z": "float"},
    },
    "hotspot_residues": {
        "required": ["spot_id", "resid", "resname"],
        "optional": [],
        "types": {"spot_id": "int", "resid": "int", "resname": "str"},
    },
    "spot_probe": {
        "required": ["spot_id", "probe_types"],
        "optional": [],
        "types": {"spot_id": "int", "probe_types": "str"},
    },
    "dais_features": {
        "required": ["system", "frame_t", "feature_id", "dim", "birth",
                     "death", "n_atoms"],
        "optional": [],
        "types": {"system": "str", "frame_t": "int", "feature_id": "int",
                  "dim": "int", "birth": "float", "death": "float",
                  "n_atoms": "int"},
    },
    "id_features": {
        "required": ["case", "control", "pair_id", "dim", "id_score",
                     "y_case_1", "y_ctrl_1", "admitted"],
        "optional": [],
        "types": {"case": "str", "control": "str", "pair_id": "int",
                  "dim": "int", "id_score": "float",
                  "y_case_1": "float", "y_ctrl_1": "float",
                  "admitted": "bool"},
    },
    "id_residues": {
        "required": ["case", "pair_id", "resid"],
        "optional": [],
        "types": {"case": "str", "pair_id": "int", "resid": "int"},
    },
    "ff_scores": {
        "required": ["spot_id", "count", "ave_score", "cor_score"],
        "optional": ["run"],
        "types": {"spot_id": "int", "count": "int", "ave_score": "float",
                  "cor_score": "float", "run": "str"},
    },
}


def schema_names():
    return tuple(SCHEMAS)


def schema_fields(name, include_optional=True):
    """Return the declared field order for a schema."""
    if name not in SCHEMAS:
        raise KeyError(f"Unknown schema {name!r}; known: {sorted(SCHEMAS)}")
    spec = SCHEMAS[name]
    fields = list(spec["required"])
    if include_optional:
        fields += list(spec["optional"])
    return fields


def _coerce(value, type_name, field, schema):
    if isinstance(value, str):
        value = value.strip()
    if type_name == "str":
        if value is None or value == "":
            raise ValueError(f"{schema}.{field}: empty string")
        return str(value)
    if type_name == "int":
        if isinstance(value, bool):
            raise ValueError(f"{schema}.{field}: bool is not an int")
        try:
            ivalue = int(value)
        except (TypeError, ValueError):
            raise ValueError(f"{schema}.{field}: {value!r} is not an int") from None
        if isinstance(value, float) and value != ivalue:
            raise ValueError(f"{schema}.{field}: {value!r} is not an integer")
        if isinstance(value, str) and str(ivalue) != value.lstrip("+"):
            # reject "1.5", "1e3", "007"-style ambiguity but allow "-3"
            try:
                if float(value) != ivalue:
                    raise ValueError
            except ValueError:
                raise ValueError(
                    f"{schema}.{field}: {value!r} is not an int") from None
        return ivalue
    if type_name == "float":
        try:
            fvalue = float(value)
        except (TypeError, ValueError):
            raise ValueError(f"{schema}.{field}: {value!r} is not a float") from None
        if np.isnan(fvalue):
            raise ValueError(f"{schema}.{field}: NaN is not allowed")
        return fvalue
    if type_name == "bool":
        if isinstance(value, bool):
            return value
        text = str(value).strip().lower()
        if text in ("true", "1", "yes"):
            return True
        if text in ("false", "0", "no"):
            return False
        raise ValueError(f"{schema}.{field}: {value!r} is not a bool")
    raise TypeError(f"Unknown type {type_name!r}")


def validate_row(name, row):
    """Validate/normalize one row dict; raise ValueError on malformed data."""
    if name not in SCHEMAS:
        raise KeyError(f"Unknown schema {name!r}")
    spec = SCHEMAS[name]
    required = spec["required"]
    optional = spec["optional"]
    allowed = set(required) | set(optional)
    missing = [f for f in required if f not in row]
    if missing:
        raise ValueError(f"{name}: missing required fields {missing}")
    unknown = [f for f in row if f not in allowed]
    if unknown:
        raise ValueError(f"{name}: unknown fields {unknown}")
    out = {}
    for field in required + optional:
        if field not in row:
            continue
        out[field] = _coerce(row[field], spec["types"][field], field, name)
    return out


def write_table(path, name, rows):
    """Validate and write rows as CSV (header always written)."""
    if name not in SCHEMAS:
        raise KeyError(f"Unknown schema {name!r}")
    rows = [validate_row(name, r) for r in rows]
    spec = SCHEMAS[name]
    fields = list(spec["required"])
    for opt in spec["optional"]:
        if any(opt in r for r in rows):
            fields.append(opt)
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields,
                                extrasaction="raise")
        writer.writeheader()
        for row in rows:
            writer.writerow({f: row[f] for f in fields})
    return path


def read_table(path, name):
    """Read + validate a CSV written by :func:`write_table`."""
    if name not in SCHEMAS:
        raise KeyError(f"Unknown schema {name!r}")
    spec = SCHEMAS[name]
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ValueError(f"{name}: {path} has no header")
        header = list(reader.fieldnames)
        missing = [f for f in spec["required"] if f not in header]
        if missing:
            raise ValueError(f"{name}: header missing {missing}: {header}")
        unknown = [f for f in header
                   if f not in set(spec["required"]) | set(spec["optional"])]
        if unknown:
            raise ValueError(f"{name}: header has unknown fields {unknown}")
        rows = []
        for line_no, raw in enumerate(reader, start=2):
            if None in raw:
                raise ValueError(
                    f"{name}:{line_no}: too many columns: {raw[None]}")
            try:
                rows.append(validate_row(name, raw))
            except ValueError as exc:
                raise ValueError(f"{name}:{line_no}: {exc}") from None
    return rows


def write_hotspot_voxels(path, voxel_map):
    """Write per-spot voxel index arrays to a compressed NPZ.

    Parameters
    ----------
    voxel_map : dict[int, numpy.ndarray]
        spot_id -> (N,3) integer voxel indices (exact sets).
    """
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    payload = {}
    for spot_id, vox in voxel_map.items():
        arr = np.asarray(vox, dtype=np.int32)
        if arr.size == 0:
            arr = arr.reshape(0, 3)
        if arr.shape[1] != 3:
            raise ValueError(f"spot {spot_id}: voxel array must be (N,3)")
        payload[f"spot_{int(spot_id)}"] = arr
    np.savez_compressed(path, **payload)
    return path


def read_hotspot_voxels(path):
    """Read an NPZ written by :func:`write_hotspot_voxels`."""
    out = {}
    with np.load(path) as data:
        for key in data.files:
            if not key.startswith("spot_"):
                raise ValueError(f"Unexpected NPZ key {key!r}")
            spot_id = int(key[len("spot_"):])
            arr = np.asarray(data[key], dtype=np.int64).reshape(-1, 3)
            out[spot_id] = arr
    return out


def write_spot_probe_toml(path, spot_probe, zero_based=True):
    """Write the oracle-style ``spot_probe.toml`` analog.

    ``spot_probe`` maps 1-based spot_id -> iterable of probe names.  The
    original writes ``Patch {i}`` with a 0-based index (its internal
    enumeration), so by default line ``Patch {spot_id-1}`` is emitted to
    make the file directly comparable.  A companion ``spot_probe.csv``
    (1-based, via :func:`write_table`) is the authoritative handoff.
    """
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    with open(path, "w") as handle:
        for spot_id in sorted(spot_probe):
            probes = sorted(spot_probe[spot_id])
            if not probes:
                continue
            idx = spot_id - 1 if zero_based else spot_id
            handle.write(f"Patch {idx} = {', '.join(probes)}\n")
    return path
