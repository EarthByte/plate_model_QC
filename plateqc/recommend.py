"""Recommendations: what to change in a model, derived from a finished assessment.

The report of a run lists shortcomings. This module turns the largest of them
into instructions for the person who maintains the model: which plate or
boundary, at what time, what is wrong and in which direction to correct it.
One recommendation is written per episode (an issue that persists through
time), in the order of the quality it costs, and a few more follow from the
diagnostics that describe the model as a whole.

Each recommendation says what the evidence is. It is a pointer to a place
worth opening in GPlates, not a verdict: the observation behind it may be the
part that is wrong.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import figures, scoring

# what to do about an episode of each criterion; {plates}, {span}, {detail} are filled in
ACTION = {
    "topology": "Repair the plate polygons at {span} Ma ({where}): {detail}.",
    "continental_overlap": "Separate the overlapping blocks at {span} Ma ({where}): {detail}. Revise the fit or "
                           "the rotation of one of the two.",
    "crust_on_plate": "Check the continental block and the plate it lies in ({where}) at {span} Ma: {detail}. "
                      "Either a boundary is missing or the block's rotation departs from that of its plate.",
    "boundary_kinematics": "Check the boundary '{feature}' at {span} Ma ({where}): {detail}. Either its type or "
                           "the relative motion of the two plates is wrong.",
    "kinematic_continuity": "Smooth the motion of {where} around {peak:g} Ma: {detail}. Look for a misplaced "
                            "finite rotation or a change of the plate circuit at that time.",
    "plate_speed": "Slow down {where} at {span} Ma: {detail}. Check the finite rotations that bound this "
                   "interval.",
    "boundary_rates": "Check the rate across '{feature}' at {span} Ma ({where}): {detail}.",
    "seafloor_spreading": "Revise the rotation between {where} around {peak:g} Ma: {detail}.",
    "paleolatitude": "Move {where} at {span} Ma{direction}. Worst case: {detail}.",
    "paleolatitude_undirected": "Check the latitude of {where} at {span} Ma{direction}. Worst case: {detail}.",
    "declination": "Turn {where} at {span} Ma: {detail}.",
    "climate_lithology": "Check the latitude of {where} at {span} Ma{direction}. Worst case: {detail}.",
    "arc_magmatism": "Check the subduction zones near {where} at {span} Ma: {detail}. A trench is missing, "
                     "misplaced, or has the wrong polarity.",
    "arc_zircon": "Check the subduction zones near {where} at {span} Ma: {detail}.",
    "detrital_zircon": "Check for a missing subduction zone near {where} at {span} Ma: {detail}.",
    "metamorphism": "Check the convergent boundaries near {where} at {span} Ma: {detail}.",
    "ophiolites": "Check for a missing convergent boundary near {where} at {span} Ma: {detail}.",
    "net_rotation": "Revise the absolute reference frame at {span} Ma: {detail}.",
    "trench_migration": "Check the absolute motion of the overriding plate along '{feature}' at {span} Ma "
                        "({where}): {detail}.",
    "hotspot_tracks": "Check the absolute motion of {where} at {span} Ma: {detail}.",
    "driving_forces": "Check the subduction zones and the motion of {where} at {span} Ma: {detail}. Slab pull "
                      "drives a plate towards its trenches; a trench may be missing or misplaced, its polarity "
                      "reversed, or the absolute motion of the plate wrong.",
}


def _direction(signed, crit, pid, t_old, t_young, agree=0.75):
    """Words for the latitude offset of a plate over an episode.

    A direction is named when the median offset is at least 5 degrees and at
    least `agree` of the times with data have the plate off to the same side.
    When the data pull both ways the text says so, because the remedy is then
    a look at the data and not a move of the plate. '' if nothing can be said."""
    tab = signed.get(crit)
    if tab is None or pid is None or not np.isfinite(pid):
        return ""
    v = tab[(tab["pid"] == pid) & (tab["time"] <= t_old) & (tab["time"] >= t_young)]["offset"]
    v = v[v != 0]
    if not len(v):
        return ""
    north = float((v > 0).mean())
    if abs(v.median()) >= 5.0 and max(north, 1 - north) >= agree:
        way = "south" if v.median() > 0 else "north"
        return (f" towards the {way} (the model has it about {abs(v.median()):.0f} deg too far "
                f"{'north' if way == 'south' else 'south'})")
    if len(v) >= 3 and min(north, 1 - north) > 1 - agree:
        return (f" (the data disagree on the direction: at {100 * north:.0f}% of the times with data the model "
                f"has it too far north, at the others too far south)")
    return ""


def recommendations(res, cfg, n=20):
    """Table of recommendations for a run, most important first.

    Columns: `priority` (rank), `share_pct` (share of all quality lost by the
    model that the underlying episode accounts for; empty for recommendations
    from diagnostics), `time` (Ma), `criterion`, `where`, `action`."""
    from .video import signed_latitude_offsets
    ep, issues = res["episodes"], res["issues"]
    step = float(cfg["time"]["step"])
    total = float(issues["qloss"].sum() * step) if len(issues) else 0.0
    signed = signed_latitude_offsets(res, cfg) if len(issues) else {}
    rows, covered = [], []
    if len(ep):
        for r in ep.sort_values("score", ascending=False).head(n).to_dict("records"):
            crit = r["criterion"]
            against = _overlapping(res, r) if crit == "driving_forces" else []
            span = f"{r['t_old']:g}" if r["t_old"] == r["t_young"] else f"{r['t_old']:g}-{r['t_young']:g}"
            direction = _direction(signed, crit, r.get("plate_a_id"), r["t_old"], r["t_young"])
            key = crit + "_undirected" if crit == "paleolatitude" and not direction.startswith(" towards") else crit
            text = ACTION.get(key, "Check {where} at {span} Ma: {detail}.").format(
                span=span, where=scoring.who(r), feature=str(r.get("feature") or "unnamed"),
                detail=str(r.get("detail") or "").rstrip("."), peak=float(r.get("peak_time", r["t_old"])),
                direction=direction)
            for x in against:                      # the part of the episode in which the plate moves against its slabs
                covered.append(x["_row"])
                text += " " + _against_text(x)
            rows.append(dict(share_pct=100 * r["score"] / total if total > 0 else np.nan, time=span,
                             criterion=figures.LABELS.get(crit, crit), where=scoring.who(r), action=text))
    rows += _from_diagnostics(res, cfg, covered)
    out = pd.DataFrame(rows, columns=["share_pct", "time", "criterion", "where", "action"])
    out.insert(0, "priority", np.arange(1, len(out) + 1))
    return out


def _overlapping(res, episode):
    """Entries of the list of plates that move against their slabs for the plate and interval of an episode."""
    tab = res.get("mantle", {}).get("against_slab_pull")
    if tab is None or not len(tab):
        return []
    hit = tab[(tab["plate_id"] == episode.get("plate_a_id")) & (tab["t_old"] >= episode["t_young"])
              & (tab["t_young"] <= episode["t_old"])]
    return [dict(x, _row=i) for i, x in zip(hit.index, hit.to_dict("records"))]


def _against_text(x):
    """What the list says about one entry: where the plate moves against its slabs, for how long, at what angle."""
    span = f"{x['t_old']:g}" if x["t_old"] == x["t_young"] else f"{x['t_old']:g}-{x['t_young']:g}"
    own = "" if pd.isna(x["angle_deg"]) else f"{x['angle_deg']:.0f} deg in the frame of the model and "
    return (f"At {span} Ma the plate moves away from the trenches at which it subducts ({x['trench_km']:.0f} km) for "
            f"{x['duration_myr']:g} Myr, at {own}{x['angle_nnr_deg']:.0f} deg without net rotation to the pull of its "
            f"slabs.")


def _against_slab_pull(res, covered, n=5):
    """One recommendation per plate that moves against its slabs, from the largest `n` entries of the list.

    Entries that an episode of the criterion Driving forces has already taken up (`covered`, their row
    numbers in the list) are left out."""
    tab = res.get("mantle", {}).get("against_slab_pull")
    rows = []
    if tab is None or not len(tab):
        return rows
    for i, x in zip(tab.index[:n], tab.head(n).to_dict("records")):
        if i in covered:
            continue
        span = f"{x['t_old']:g}" if x["t_old"] == x["t_young"] else f"{x['t_old']:g}-{x['t_young']:g}"
        where = scoring.who(dict(plate_a=x["plate"], plate_a_id=x["plate_id"]))
        rows.append(dict(share_pct=np.nan, time=span, criterion="Plates against their slabs", where=where,
                         action=f"Check the subduction zones and the motion of {where}. {_against_text(x)} Its "
                                f"motion, the polarity of those trenches or the plate they are assigned to may "
                                f"be wrong, or the plate should be divided."))
    return rows


def _from_diagnostics(res, cfg, covered=()):
    """Recommendations that follow from the diagnostics of the model as a whole."""
    rows = _against_slab_pull(res, covered)
    m = res["metrics"]
    slab = res.get("mantle", {}).get("slab_tomography")
    if slab is not None and len(slab) and res["model"].frame == "mantle":
        a = slab[slab["slice"] == "all"].iloc[0]
        if a["n_better"] > 0.1 * a["n_shifts"]:
            side = "east" if a["best_shift_deg"] > 0 else "west"
            rows.append(dict(share_pct=np.nan, time=f"{a['age_old']:g}-{a['age_young']:g}",
                             criterion="Mantle tomography", where="global",
                             action=f"Check the longitude of the mantle reference frame: {int(a['n_better'])} of "
                                    f"{int(a['n_shifts'])} copies of the model turned about the spin axis fit the "
                                    f"slabs in the lower mantle better, the best one {abs(a['best_shift_deg']):g} deg "
                                    f"to the {side}."))
    pm = res.get("paleomag", {})
    frame = pm.get("frame")
    if frame is not None and len(frame) and "significant" in frame:
        sig = frame[frame["significant"].astype(bool) & (frame["offset_deg"] > 10)]
        if len(sig):
            worst = sig.sort_values("offset_deg", ascending=False).iloc[0]
            rows.append(dict(share_pct=np.nan, time=f"{sig['time'].max():g}-{sig['time'].min():g}",
                             criterion="Global mean pole", where="all plates",
                             action=f"Revise the paleomagnetic reference frame: in {len(sig)} time windows the mean "
                                    f"of all poles lies more than 10 deg from the spin axis, up to "
                                    f"{worst['offset_deg']:.0f} deg at {worst['time']:g} Ma. A misfit shared by all "
                                    f"plates is corrected in the frame, not plate by plate."))
    hemi = pm.get("hemisphere")
    if hemi is not None and len(hemi) and "switch" in hemi:
        sw = hemi[hemi["switch"].astype(bool)]
        if len(sw):
            names = ", ".join(sorted(set(sw["plate"].astype(str)))[:6])
            rows.append(dict(share_pct=np.nan, time=f"{sw['time'].max():g}-{sw['time'].min():g}",
                             criterion="Hemisphere of each plate", where=names,
                             action=f"Review the choice of hemisphere: {len(sw)} changes of hemisphere between "
                                    f"successive windows with poles, for {sw['plate'].nunique()} plates. Each one "
                                    f"needs a fast crossing of the equator that the same polarity would avoid."))
    v = pd.to_numeric(m[(m["criterion"] == "trench_migration") & (m["metric"] == "subducting_trenchward_pct")]["value"],
                      errors="coerce")
    t = m.loc[v.index, "time"]
    low = v < 60
    if res["model"].frame == "mantle" and low.any():
        rows.append(dict(share_pct=np.nan, time=f"{t[low].max():g}-{t[low].min():g}", criterion="Slab pull",
                         where="global",
                         action=f"Check plate motions relative to the mantle at {int(low.sum())} times: along more "
                                f"than 40% of the trench length the subducting plate does not move towards its "
                                f"trench (lowest: {v.min():.0f}% at {t[v.idxmin()]:g} Ma)."))
    return rows
