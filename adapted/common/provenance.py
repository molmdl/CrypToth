"""Run provenance: params JSON written LAST, versions, git hash, logging.

Follows the user's ``sdf_receptors.py`` conventions
(``get_library_versions`` / ``write_params_json``): every run writes a
JSON file containing all constants, input paths, library versions and the
git hash, and it is written AFTER all other artifacts so its presence
marks a completed run (DECISIONS D-10).  Overwrites in place; never
deletes.

References: Koseki et al. 2025 (JCIM 65:5567,
doi:10.1021/acs.jcim.4c02111) and the DAIS paper (CSBJ 21:2950,
doi:10.1016/j.csbj.2023.05.009).  Clean-room implementation; no AGPL
source text copied.  Deviations: 3.5 A radii (D-4); exposure
approximation; WHAM-weighted-mean aggregation replacing max-over-runs;
LOWESS is M2-only (n/a here).
"""

import datetime
import json
import logging
import os
import subprocess

import numpy as np

from .constants import CITATION_DAIS, CITATION_KOSEKI, DEVIATION_NOTES

logger = logging.getLogger(__name__)


def get_library_versions():
    """Collect versions of the libraries used by the adapted pipeline."""
    versions = {"numpy": np.__version__}
    for name in ("MDAnalysis", "scipy", "sklearn", "pandas", "gridData",
                 "statsmodels"):
        try:
            module = __import__(name)
            versions[name] = getattr(module, "__version__", "unknown")
        except Exception as exc:  # pragma: no cover - optional at import time
            versions[name] = f"unavailable ({type(exc).__name__})"
    return versions


def get_git_hash(repo_root=None):
    """Return the current git commit hash, or 'unknown' outside a repo."""
    try:
        out = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=repo_root or os.getcwd(),
            check=True, capture_output=True, text=True,
        )
        return out.stdout.strip()
    except Exception:
        return "unknown"


def _json_default(obj):
    """numpy-tolerant JSON encoder (user pattern)."""
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.floating):
        return float(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (set, frozenset)):
        return sorted(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    raise TypeError(f"Object of type {type(obj).__name__} is not JSON serializable")


def write_params_json(path, params_dict):
    """Write the run params/provenance JSON (indent=2, numpy-tolerant).

    MUST be the last artifact written by a run.  Overwrites in place.
    """
    parent = os.path.dirname(os.path.abspath(path))
    os.makedirs(parent, exist_ok=True)
    payload = dict(params_dict)
    payload.setdefault("citations", {
        "method": CITATION_KOSEKI,
        "dais": CITATION_DAIS,
    })
    payload.setdefault("deviations", DEVIATION_NOTES)
    payload.setdefault("versions", get_library_versions())
    payload.setdefault("git_hash", get_git_hash())
    payload.setdefault(
        "created_utc",
        datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
    )
    with open(path, "w") as handle:
        json.dump(payload, handle, indent=2, default=_json_default)
        handle.write("\n")
    logger.info("Wrote params/provenance JSON (last) to %s", path)
    return path


def setup_logging(log_path, quiet=False):
    """Configure root logging to a file under the run output dir + console.

    Re-configures handlers in place (safe for repeated CLI calls in one
    interpreter).  Never deletes files.
    """
    parent = os.path.dirname(os.path.abspath(log_path))
    os.makedirs(parent, exist_ok=True)
    root = logging.getLogger()
    for handler in list(root.handlers):
        root.removeHandler(handler)
        try:
            handler.close()
        except Exception:
            pass
    root.setLevel(logging.INFO)
    fmt = logging.Formatter("%(asctime)s %(levelname)s %(name)s: %(message)s")
    file_handler = logging.FileHandler(log_path, mode="w")
    file_handler.setFormatter(fmt)
    root.addHandler(file_handler)
    if not quiet:
        console = logging.StreamHandler()
        console.setFormatter(fmt)
        root.addHandler(console)
    logger.info("Logging to %s", log_path)
    return log_path


def base_run_params(stage, input_paths, output_dir, constants_dict, extra=None):
    """Assemble the common params dict skeleton for a run."""
    params = {
        "tool": {"name": "adapted-cryptoth", "stage": stage},
        # Path hygiene (DECISIONS): keep repo-relative paths as supplied;
        # never bake absolute home paths / usernames into provenance.
        "paths": {k: (os.path.normpath(v) if v is not None else None)
                  for k, v in input_paths.items()},
        "output_dir": os.path.normpath(output_dir),
        "constants": dict(constants_dict),
        "versions": get_library_versions(),
        "git_hash": get_git_hash(),
    }
    if extra:
        params.update(extra)
    return params
