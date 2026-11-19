"""Run all criteria through time and assemble the results."""
from __future__ import annotations

import multiprocessing as mp
import time as _time
import traceback

import numpy as np
import pandas as pd

from . import criteria_data as cd
from . import datasets, mantle, paleomag, scoring
from .config import resolve_path, times_from_config
from .criteria_kinematic import KINEMATIC, against_slab_pull, global_budget, slab_pull_plates
from .model import PlateModel
from .snapshot import Snap

_W = {}


def _init_worker(cfg, data):
    """Set up a worker process. Each worker loads its own plate model: pyGPlates objects cannot be
    shared between processes."""
    _W["cfg"] = cfg
    _W["data"] = data
    _W["model"] = PlateModel(cfg)


def _process_time(t):
    """All per-time work for one reconstruction time; never raises."""
    cfg, data, model = _W["cfg"], _W["data"], _W["model"]
    out = dict(time=float(t), metrics=[], issues=[], dist=None, events=[], slab=[], pull=[], error=None)
    try:
        snap = Snap(model, t, cfg)
        for name, func in KINEMATIC.items():
            c = cfg["criteria"].get(name)
            if c is None or not scoring.applicable(c, model):
                continue
            row, issues = func(snap, c)
            out["metrics"].append((name, row))
            out["issues"] += issues
        if cfg.get("diagnostics", {}).get("global_budget", {}).get("enabled", False):
            out["metrics"].append(("global_budget", global_budget(snap)))
        if model.has_topology:
            out["dist"] = cd.distance_step(snap, data, cfg)
        d = cfg.get("diagnostics", {}).get("slab_tomography", {})
        if d.get("enabled", False) and scoring.applicable(d, model):
            out["slab"] = mantle.slab_step(snap, d, cfg)
        d = cfg.get("diagnostics", {}).get("against_slab_pull", {})
        if d.get("enabled", False) and scoring.applicable(d, model):
            out["pull"] = slab_pull_plates(snap)
        for name, func in (("subduction_support", cd.subduction_support), ("collisions", cd.collisions)):
            d = cfg.get("diagnostics", {}).get(name, {})
            if d.get("enabled", False) and scoring.applicable(d, model):
                row, events = func(snap, data, d)
                out["metrics"].append((name, row))
                out["events"] += events
    except Exception:
        out["error"] = traceback.format_exc()
    return out


def run(cfg, nproc=1, log=print):
    """Evaluate the model. Returns a dict of DataFrames (see README for the tables)."""
    t0 = _time.time()
    times = times_from_config(cfg)
    log(f"plateqc: model {cfg['model']['name']}, {len(times)} times "
        f"{times.min():g}-{times.max():g} Ma, step {cfg['time']['step']:g} Myr")
    max_age = cfg["model"].get("max_age")
    if max_age is not None and times.max() > float(max_age):
        log(f"  WARNING: times older than the model's max_age ({float(max_age):g} Ma) are requested. "
            f"Beyond max_age velocities are read over the stage after each time and kinematic "
            f"continuity is not scored: set model.max_age to the oldest time the model covers.")
    model = PlateModel(cfg)
    log(f"  model loaded ({_time.time() - t0:.0f} s); frame: {model.frame_text()}")
    skipped = scoring.not_applicable(cfg, model)
    if skipped:
        log("  model without plate boundaries: not evaluated: " + ", ".join(skipped))
    for what, path in datasets.auxiliary_inputs(cfg, model):
        if not path.exists():
            raise FileNotFoundError(f"{what}: {path} does not exist (run 'python -m plateqc check' to list "
                                    f"what a run needs)")
    data = cd.prepare(datasets.load_all(cfg, model, log), cfg, times)
    log(f"  datasets ready ({_time.time() - t0:.0f} s)")

    results = []
    every = max(1, len(times) // 20)
    if nproc > 1:
        ctx = mp.get_context("spawn")
        with ctx.Pool(nproc, initializer=_init_worker, initargs=(cfg, data)) as pool:
            for k, r in enumerate(pool.imap_unordered(_process_time, list(times), chunksize=4)):
                results.append(r)
                if (k + 1) % every == 0:
                    log(f"  {k + 1}/{len(times)} times ({_time.time() - t0:.0f} s)")
    else:
        _W.update(cfg=cfg, data=data, model=model)
        for k, t in enumerate(times):
            results.append(_process_time(t))
            if (k + 1) % every == 0:
                log(f"  {k + 1}/{len(times)} times ({_time.time() - t0:.0f} s)")
    results.sort(key=lambda r: r["time"])

    failures = pd.DataFrame([dict(time=r["time"], error=r["error"]) for r in results if r["error"]],
                            columns=["time", "error"])
    for r in failures.itertuples():
        log(f"  WARNING {r.time:g} Ma failed: {r.error.strip().splitlines()[-1]}")

    metrics = []
    for r in results:
        for name, row in r["metrics"]:
            for k, v in row.items():
                metrics.append((r["time"], name, k, v))
    metrics = pd.DataFrame(metrics, columns=["time", "criterion", "metric", "value"])
    issues = [i for r in results for i in r["issues"]]
    events = pd.DataFrame([e for r in results for e in r["events"]])
    dist = [r["dist"] for r in results if r["dist"] is not None and len(r["dist"])]
    records = pd.concat(dist, ignore_index=True) if dist else pd.DataFrame()

    # ---- criteria scored after the loop
    series = metrics[metrics["metric"].isin(["score", "n"])].pivot_table(
        index=["time", "criterion"], columns="metric", values="value", aggfunc="first").reset_index()
    series = series[series["criterion"].isin(KINEMATIC)]
    series[["score", "n"]] = series[["score", "n"]].astype(float)
    tables = {}
    extra = []
    c = cfg["criteria"].get("paleolatitude", {})
    if c.get("enabled", True):
        s, iss, tab = cd.score_paleolatitude(model, data, c, times)
        if s is not None:
            extra.append(s.assign(criterion="paleolatitude"))
            issues += iss
            tables["paleolatitude"] = tab
    c = cfg["criteria"].get("declination", {})
    if c.get("enabled", False) and len(tables.get("paleolatitude", [])):
        s, iss, tab = cd.score_declination(model, tables["paleolatitude"], c)
        if s is not None and len(s):
            extra.append(s.assign(criterion="declination"))
            issues += iss
            tables["declination"] = tab
    pm = {}
    d = cfg.get("diagnostics", {}).get("paleomag_frame", {})
    if d.get("enabled", False) and len(tables.get("paleolatitude", [])):
        pm["frame"], pm["plates"] = paleomag.frame_and_plates(model, tables["paleolatitude"], d, times)
        pm["hemisphere"] = paleomag.hemisphere_tracks(model, tables["paleolatitude"], d, times)
    c = cfg["criteria"].get("climate_lithology", {})
    if c.get("enabled", False):
        s, iss, tab = cd.score_lithologies(model, data, c, times)
        if s is not None:
            extra.append(s.assign(criterion="climate_lithology"))
            issues += iss
            tables["climate_lithology"] = tab
    c = cfg["criteria"].get("hotspot_tracks", {})
    if c.get("enabled", False) and scoring.applicable(c, model):
        assoc = cd.hotspot_table(resolve_path(cfg, c["associations"]))
        s, iss, tab = cd.score_hotspots(model, data, c, times, assoc)
        extra.append(s.assign(criterion="hotspot_tracks"))
        issues += iss
        tables["hotspot_tracks"] = tab
    c = cfg["criteria"].get("seafloor_spreading", {})
    if c.get("enabled", False) and scoring.applicable(c, model):
        s, iss, tab = cd.score_isochrons(model, data, c, times)
        extra.append(s.assign(criterion="seafloor_spreading"))
        issues += iss
        tables["seafloor_spreading"] = tab
    n_unrec = 0
    if len(records):
        n_unrec = int((~records.drop_duplicates(["ds", "i"])["ok"]).sum())
    for name in cd.DISTANCE_CRITERIA:
        c = cfg["criteria"].get(name, {})
        if c.get("enabled", False) and scoring.applicable(c, model):
            s, iss, tab = cd.score_distance_criterion(model, name, c, data, records, times)
            extra.append(s.assign(criterion=name))
            issues += iss
            tables[name] = tab
    for s in extra:
        if not len(s):                       # a criterion without data in the time range of the run
            continue
        for col in s.columns:
            if col not in ("time", "criterion"):
                metrics = pd.concat([metrics, pd.DataFrame({
                    "time": s["time"], "criterion": s["criterion"], "metric": col, "value": s[col]})])
        series = pd.concat([series, s[["time", "criterion", "score", "n"]]], ignore_index=True)

    mt = {}
    d = cfg.get("diagnostics", {}).get("slab_tomography", {})
    if d.get("enabled", False) and scoring.applicable(d, model):
        mt["slab_tomography"], mt["slab_tomography_shifts"] = mantle.summarise(
            [(r["time"], r["slab"]) for r in results if r.get("slab")], d)
    d = cfg.get("diagnostics", {}).get("against_slab_pull", {})
    if d.get("enabled", False) and scoring.applicable(d, model):
        mt["slab_pull"] = pd.DataFrame([x for r in results for x in r["pull"]])
        mt["against_slab_pull"] = against_slab_pull(mt["slab_pull"], d, cfg)

    issues = pd.DataFrame(issues)
    crit = scoring.criterion_table(cfg, model, times)
    # a frame-bound criterion counts only where the model is in its frame; the other metrics stay
    is_score = metrics["metric"].isin(["score", "n"])
    kept, series, issues = scoring.restrict_to_frames([metrics[is_score], series, issues], cfg, model, times)
    metrics = pd.concat([metrics[~is_score], kept], ignore_index=True)
    quality = scoring.windowed_quality(series, crit, cfg, times)
    issues = scoring.weight_issues(issues, quality, crit)
    ep = scoring.episodes(issues[issues["qloss"] > 0], cfg) if len(issues) else pd.DataFrame()
    ev_ep = (scoring.episodes(events, cfg, measure="length_km", group=("diagnostic",))
             if len(events) else pd.DataFrame())
    log(f"  done in {_time.time() - t0:.0f} s: mean Q = {np.nanmean(quality['Q']):.3f}, "
        f"{len(issues)} issues in {len(ep)} episodes")
    return dict(times=times, criteria=crit, series=series, metrics=metrics.reset_index(drop=True),
                quality=quality, issues=issues, episodes=ep, events=events, event_episodes=ev_ep,
                failures=failures, tables=tables, paleomag=pm, mantle=mt, model=model, data=data,
                info=dict(runtime_s=_time.time() - t0, n_unreconstructable=n_unrec, not_applicable=skipped,
                          dataset_sizes={k: int(len(v)) for k, v in data.items()}))
