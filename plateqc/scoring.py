"""From criterion scores to the quality factor and the ranked list of shortcomings.

Each criterion c delivers a score s_c(t) in [0, 1] and an evidence count
n_c(t) at every evaluated time. The quality factor at time t is

    Q(t) = sum_c w_c e_c(t) S_c(t) / sum_c w_c e_c(t)

where S_c is the score averaged over the moving window centred on t, w_c the
weight that follows from the criterion's rank, and e_c the evidence factor:
1 for criteria computed from the model alone, N / (N + N_half) for criteria
that rest on N independent observations inside the window. A criterion
without data in a window therefore drops out of Q there instead of pulling it
up or down, and `coverage` records how much of the total weight was active.
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def applicable(c, model):
    """Can a criterion or diagnostic with configuration `c` be evaluated for this model?"""
    return c.get("enabled", True) and not (c.get("needs") == "topology"
                                           and not getattr(model, "has_topology", True))


def not_applicable(cfg, model):
    """Enabled criteria that cannot be evaluated because the model has no plate boundaries."""
    return [name for name, c in cfg["criteria"].items()
            if c.get("enabled", True) and not applicable(c, model)]


def _frame_at(model, t):
    """Frame of the model at time `t` (a model without frame intervals has one frame)."""
    return model.frame_at(t) if hasattr(model, "frame_at") else model.frame


def criterion_table(cfg, model, times=None):
    """Rank, weight and status of every enabled criterion that applies to this model.

    A criterion bound to a frame (`frames:`) is scored if the model is in such
    a frame at any of `times`; `restrict_to_frames` then confines it to them."""
    present = {model.frame} if times is None else {_frame_at(model, t) for t in times}
    rows = []
    for name, c in cfg["criteria"].items():
        if not applicable(c, model):
            continue
        scored, note = True, ""
        if "frames" in c and not present & set(c["frames"]):
            scored, note = False, f"diagnostic only: needs a {'/'.join(c['frames'])} frame, model frame is {model.frame}"
        elif "frames" in c and present - set(c["frames"]):
            note = f"scored at the times at which the model is in a {'/'.join(c['frames'])} frame"
        if name in ("paleolatitude", "declination", "climate_lithology") and not getattr(
                model, "has_paleomag_frame", model.paleomag_anchor is not None):
            scored, note = False, "not evaluated: no paleomagnetic frame given for the model"
        rows.append(dict(criterion=name, rank=float(c.get("rank", 99)), explicit=c.get("weight"),
                         scored=scored, data=bool(c.get("datasets")), note=note))
    tab = pd.DataFrame(rows).sort_values(["rank", "criterion"]).reset_index(drop=True)
    return rank_weights(tab).drop(columns="explicit")


def restrict_to_frames(tables, cfg, model, times):
    """Confine frame-bound criteria to the times at which the model is in their frame.

    `tables` are data frames with the columns `time` and `criterion` (scores,
    issues); for a criterion that is scored in part of the run, the rows at the
    times of another frame are dropped. A model with one frame is untouched,
    and so is a criterion that is not scored at all (it stays a diagnostic)."""
    frames = {float(t): _frame_at(model, t) for t in times}
    if len(set(frames.values())) < 2:
        return tables
    out = []
    for tab in tables:
        if len(tab) and {"time", "criterion"} <= set(tab.columns):
            drop = np.zeros(len(tab), dtype=bool)
            for name, c in cfg["criteria"].items():
                if "frames" in c and set(frames.values()) & set(c["frames"]):
                    other = np.array([frames.get(float(t), model.frame) not in c["frames"] for t in tab["time"]])
                    drop |= (tab["criterion"].values == name) & other
            tab = tab[~drop].reset_index(drop=True)
        out.append(tab)
    return out


def rank_weights(tab):
    """Add the column `weight` to a table of criteria with the columns `rank`, `scored` and `explicit`.

    The scored criteria receive rank-order-centroid weights; criteria that
    share a rank share the mean of the weights of their positions; an explicit
    weight replaces the one from the rank; the weights are then normalised to
    sum to 1. Criteria that are not scored receive 0."""
    tab = tab.copy()
    sc = tab[tab["scored"]].copy()
    K = len(sc)
    # rank-order-centroid weights; tied ranks share the mean of their positions' weights
    pos = np.array([sum(1.0 / j for j in range(k, K + 1)) / K for k in range(1, K + 1)])
    sc["weight"] = pos
    sc["weight"] = sc.groupby("rank")["weight"].transform("mean")
    has = sc["explicit"].notna()
    sc.loc[has, "weight"] = sc.loc[has, "explicit"].astype(float)
    sc["weight"] /= sc["weight"].sum()
    tab["weight"] = 0.0
    tab.loc[sc.index, "weight"] = sc["weight"]
    return tab


def parse_weighting(ranks=None, weights=None):
    """User weighting from command-line pairs: `ranks` and `weights` are lists of "criterion=value".

    Returns {criterion: {"rank": r}} and {criterion: {"weight": w}} merged into one dict. A rank sets the
    criterion's place in the rank-order-centroid weights; a weight replaces the weight that follows from
    the rank (before all weights are normalised to sum to 1); a weight of 0 keeps the criterion out of
    the quality factor."""
    out = {}
    for key, items, cast in (("rank", ranks, float), ("weight", weights, float)):
        for item in items or []:
            name, sep, value = str(item).partition("=")
            if not sep or not name.strip():
                raise ValueError(f"expected criterion=value, got '{item}'")
            v = cast(value)
            if v < 0 or (key == "rank" and v == 0):
                raise ValueError(f"{key} of {name} must be {'positive' if key == 'rank' else 'zero or positive'}: {value}")
            out.setdefault(name.strip(), {})[key] = v
    return out


def apply_weighting(crit, weighting=None, explicit=None):
    """Weights of a criteria table (columns criterion, rank, scored) with user choices applied.

    `explicit` gives weights already set in a run's configuration ({criterion: weight}); `weighting`
    (from parse_weighting) changes ranks and weights on top of them. Unknown criteria raise ValueError."""
    tab = crit.copy()
    tab["explicit"] = [(explicit or {}).get(c) for c in tab["criterion"]]
    for name, w in (weighting or {}).items():
        if name not in set(tab["criterion"]):
            raise ValueError(f"criterion '{name}' is not scored here; scored: {', '.join(tab['criterion'])}")
        if "rank" in w:
            tab.loc[tab["criterion"] == name, "rank"] = float(w["rank"])
        if "weight" in w:
            tab.loc[tab["criterion"] == name, "explicit"] = float(w["weight"])
    tab["explicit"] = pd.to_numeric(tab["explicit"], errors="coerce")
    tab = rank_weights(tab.sort_values(["rank", "criterion"]).reset_index(drop=True))
    return tab.drop(columns="explicit")


def windowed_quality(series, crit, cfg, times):
    """Moving-window scores, evidence factors and the quality factor on `times`."""
    W = float(cfg["window_myr"])
    n_half = float(cfg["scoring"]["evidence_half_count"])
    times = np.asarray(times, dtype=float)
    out = pd.DataFrame({"time": times})
    in_win = np.abs(times[:, None] - times[None, :]) <= W / 2 + 1e-9
    num = np.zeros(len(times))
    den = np.zeros(len(times))
    parts = {"internal": [np.zeros(len(times)), np.zeros(len(times))],
             "data": [np.zeros(len(times)), np.zeros(len(times))]}
    for r in crit.itertuples():
        s = series[series["criterion"] == r.criterion].set_index("time")
        score = s["score"].reindex(times).values.astype(float)
        n = s["n"].reindex(times).fillna(0).values.astype(float)
        ok = np.isfinite(score)
        wts = np.where(ok, n if r.data else 1.0, 0.0)
        sw = (in_win * wts[None, :]).sum(axis=1)
        S = np.divide((in_win * (wts * np.nan_to_num(score))[None, :]).sum(axis=1), sw,
                      out=np.full(len(times), np.nan), where=sw > 0)
        e = sw / (sw + n_half) if r.data else (sw > 0).astype(float)
        out[f"s_{r.criterion}"] = S
        out[f"e_{r.criterion}"] = e
        out[f"n_{r.criterion}"] = sw if r.data else np.nan
        if r.weight > 0:
            we = r.weight * np.where(np.isfinite(S), e, 0.0)
            num += we * np.nan_to_num(S)
            den += we
            key = "data" if r.data else "internal"
            parts[key][0] += we * np.nan_to_num(S)
            parts[key][1] += we
    out["Q"] = np.divide(num, den, out=np.full(len(times), np.nan), where=den > 0)
    out["coverage"] = den / crit["weight"].sum()
    for key, (a, b) in parts.items():
        out[f"Q_{key}"] = np.divide(a, b, out=np.full(len(times), np.nan), where=b > 0)
    for r in crit.itertuples():
        if r.weight > 0:
            S, e = out[f"s_{r.criterion}"].values, out[f"e_{r.criterion}"].values
            out[f"loss_{r.criterion}"] = np.divide(
                r.weight * np.where(np.isfinite(S), e, 0.0) * (1 - np.nan_to_num(S, nan=1.0)), den,
                out=np.zeros(len(times)), where=den > 0)
    return out


def weight_issues(issues, quality, crit):
    """Add `qloss`: the share of (1 - Q) at its time that each issue accounts for."""
    if not len(issues):
        return issues.assign(qloss=[])
    q = quality.set_index("time")
    wsum = sum(r.weight * q[f"e_{r.criterion}"].where(q[f"s_{r.criterion}"].notna(), 0.0)
               for r in crit.itertuples() if r.weight > 0)
    issues = issues.copy()
    issues["qloss"] = 0.0
    for r in crit.itertuples():
        m = issues["criterion"] == r.criterion
        if not m.any() or r.weight <= 0:
            continue
        t = issues.loc[m, "time"]
        e = q[f"e_{r.criterion}"].reindex(t).values
        d = wsum.reindex(t).values
        issues.loc[m, "qloss"] = issues.loc[m, "loss"].values * np.divide(
            r.weight * e, d, out=np.zeros(len(t)), where=d > 0)
    return issues


def _mode(x, w):
    """Most frequent non-empty label, weighted by `w`."""
    s = pd.Series(np.asarray(w, dtype=float), index=np.asarray(x, dtype=object))
    s = s[[bool(k) for k in s.index]]
    return s.groupby(level=0).sum().idxmax() if len(s) else ""


def episodes(issues, cfg, measure="qloss", group=("criterion",)):
    """Merge issues that persist through time into episodes, ranked by integrated loss.

    Issues are grouped by criterion, plate pair and region; within a group a new
    episode starts where consecutive issues are further apart in time than the
    window. `score` integrates the chosen measure over time (quality points x Myr).
    """
    if not len(issues):
        return pd.DataFrame()
    step = float(cfg["time"]["step"])
    gap = max(float(cfg["window_myr"]), 2 * step)
    d = issues.copy()
    d["_a"] = d["plate_a_id"].fillna(-1)
    d["_b"] = d["plate_b_id"].fillna(-1)
    d["_r"] = d.get("region", "").fillna("") if "region" in d else ""
    keys = list(group) + ["_a", "_b", "_r"]
    rows = []
    for key, g in d.groupby(keys, sort=False):
        g = g.sort_values("time")
        t = g["time"].values
        run = np.concatenate([[0], np.cumsum(np.diff(t) > gap)])
        for _, e in g.groupby(run):
            per_t = e.groupby("time")[measure].sum()
            peak_t = per_t.idxmax()
            at_peak = e[e["time"] == peak_t].sort_values(measure, ascending=False).iloc[0]
            val = e["value"].values.astype(float)
            rows.append(dict(
                **{k: v for k, v in zip(group, key[:len(group)])},
                t_old=float(e["time"].max()),
                t_young=float(e["time"].min()), n_times=int(e["time"].nunique()),
                score=float(per_t.sum() * step), peak=float(per_t.max()), peak_time=float(peak_t),
                plate_a_id=key[len(group)], plate_b_id=key[len(group) + 1],
                plate_a=_mode(e["plate_a"], e[measure]), plate_b=_mode(e["plate_b"], e[measure]),
                region=key[len(group) + 2], feature=_mode(e["feature"], e[measure]),
                value=float(val[np.nanargmax(np.abs(val))]) if np.isfinite(val).any() else np.nan,
                unit=at_peak.get("unit", ""),
                extent=(float(np.nanmax(e["extent"]))
                        if "extent" in e and e["extent"].notna().any() else np.nan),
                extent_unit=at_peak.get("extent_unit", ""),
                lon=float(at_peak["lon"]), lat=float(at_peak["lat"]),
                detail=at_peak.get("detail", "")))
    ep = pd.DataFrame(rows).sort_values("score", ascending=False).reset_index(drop=True)
    return ep


def who(row):
    """Readable location of an issue or episode: plates and/or region."""
    a, b = str(row.get("plate_a") or ""), str(row.get("plate_b") or "")
    ida, idb = row.get("plate_a_id"), row.get("plate_b_id")

    def lab(name, pid):
        """Plate name with its ID, or 'plate <ID>' for a plate without a name."""
        if pid is None or not np.isfinite(pid) or pid < 0:
            return name
        return f"{name} ({int(pid)})" if name and name != str(int(pid)) else f"plate {int(pid)}"

    la, lb = lab(a, ida), lab(b, idb)
    if la and la == lb:
        plates = f"two polygons of {la}"                    # two polygons that carry the same plate ID
    else:
        plates = " / ".join(x for x in (la, lb) if x)
    region = str(row.get("region") or "")
    if plates and region:
        return f"{plates}; {region}"
    return plates or region or "global"
