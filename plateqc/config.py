"""Configuration: defaults merged with a model file and command-line overrides."""
from __future__ import annotations

import copy
from pathlib import Path

import numpy as np
import yaml

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_CONFIG = PROJECT_ROOT / "config" / "default.yaml"


def _merge(base, extra):
    """Recursive merge of two nested dictionaries; the values of `extra` win and `base` is left untouched."""
    out = copy.deepcopy(base)
    for k, v in (extra or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _merge(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


def load_config(model_config, overrides=None):
    """Run configuration: config/default.yaml <- model YAML <- overrides."""
    with open(DEFAULT_CONFIG) as fh:
        cfg = yaml.safe_load(fh)
    model_config = Path(model_config).expanduser().resolve()
    with open(model_config) as fh:
        cfg = _merge(cfg, yaml.safe_load(fh))
    cfg = _merge(cfg, overrides or {})
    cfg["_model_config_path"] = str(model_config)
    cfg["_project_root"] = str(PROJECT_ROOT)
    return cfg


def resolve_path(cfg, p):
    """Absolute path for `p`: as given if absolute, else relative to the project root."""
    if p is None:
        return None
    p = Path(str(p)).expanduser()
    return p if p.is_absolute() else Path(cfg["_project_root"]) / p


def times_from_config(cfg):
    """Evaluated reconstruction times in Ma, youngest first, from `time.min`, `time.max` and `time.step`."""
    t = cfg["time"]
    return np.arange(float(t["min"]), float(t["max"]) + 1e-9, float(t["step"]))


def public_config(cfg):
    """Configuration without the private bookkeeping keys (for the run manifest)."""
    return {k: v for k, v in cfg.items() if not k.startswith("_")}
