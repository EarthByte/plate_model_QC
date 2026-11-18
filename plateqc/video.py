"""Videos of a finished run: one per criterion, global maps through time.

Every frame is a global map of the model at one reconstruction time, drawn
with PyGMT: plates coloured by the score that the criterion loses on them at
that time, continental crust, plate boundaries by type, velocity arrows in
the frame of the model, and the detected issues as circles. Played through
time, a video shows when and on which plates a criterion finds fault with the
reconstruction.

The two criteria that test latitude, paleolatitude and climate lithologies,
are drawn differently: a plate is coloured by how far the model has it too
far north (red) or too far south (blue), in degrees, so that the direction of
the correction is visible and not only the size of the misfit. The
declination criterion is drawn the same way: a plate is coloured by how far
the model has it turned anticlockwise (red) or clockwise (blue) of the
orientation its paleomagnetic sites give. That criterion judges a plate only
at the time steps at which it has enough sites, so each judged step, with its
colour, its issue and its score, stays on screen for 10 Myr either side.

`python -m plateqc video <results folder>` reads the tables of the run,
resolves the model again at every frame time and writes
`videos/<criterion>.mp4` into the results folder. PyGMT (with GMT) and ffmpeg
must be installed. Frames are not kept: each worker draws into one temporary
file that it overwrites, and the images are streamed straight into ffmpeg, so
a video run writes one file per criterion and nothing else. All videos of
one frame width have the same pixel size: every image is placed on a white
canvas of fixed size, so that neither a wider label nor a longer legend can
change the size of a frame.
"""
from __future__ import annotations

import math
import multiprocessing as mp
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from . import figures, geo
from .snapshot import Snap

BOUNDARY_STYLE = (("SubductionZone", "#0072B2", "Subduction zone"), ("MidOceanRidge", "#D55E00", "Ridge"),
                  (None, "gray35", "Other boundary"))
FRAME_WIDTH_CM, FRAME_DPI = 20.0, 110
# criteria drawn by a signed offset in degrees: the offset at which the colours saturate, and the label
SIGNED = {"paleolatitude": (20.0, "Model too far south (-) or north (+), degrees"),
          "climate_lithology": (20.0, "Model too far south (-) or north (+), degrees"),
          "declination": (40.0, "Model turned clockwise (-) or anticlockwise (+), degrees")}
# criteria judged at few time steps: the time, in Myr either side, over which a judged step stays on screen
HOLD_MYR = {"declination": 10.0}
_W = {}


def canvas(width_cm=FRAME_WIDTH_CM, dpi=FRAME_DPI):
    """Pixel size (width, height) of a video for maps `width_cm` wide.

    The map (twice as wide as high) leaves 0.5 cm for annotation beside it and
    2.1 cm for the heading, legend and colour bar; both numbers are even, as
    the video encoding requires."""
    def even(cm):
        return 2 * math.ceil(cm / 2.54 * dpi / 2.0 - 1e-9)
    return even(width_cm + 0.5), even(0.5 * width_cm + 2.1)


def plate_loss(issues_t):
    """Score lost on each plate at one time: {criterion: {plate ID: loss}}.

    The loss of an issue is credited to its plate; an issue on a boundary is
    shared equally between the two plates."""
    out = {}
    for crit, g in issues_t.groupby("criterion"):
        both = g["plate_b_id"].notna().values
        a = pd.Series(np.where(both, 0.5, 1.0) * g["loss"].values, index=g["plate_a_id"].values)
        b = pd.Series(0.5 * g["loss"].values[both], index=g["plate_b_id"].values[both])
        s = pd.concat([a[a.index.notna()], b]).groupby(level=0).sum()
        out[crit] = {int(k): float(v) for k, v in s.items()}
    return out


def signed_latitude_offsets(res, cfg):
    """How far north (+) or south (-) of the observations the model has each plate, in degrees.

    Returns {criterion: table with `time`, `pid`, `offset`} for the criteria
    that test latitude. Paleomagnetic poles and lithologies constrain the
    distance from the equator, so the misfit of a datum is first a distance
    too far poleward or too far equatorward; with the hemisphere in which the
    model has the site it becomes too far north or too far south. A plate
    carries the median over its poles of a time step (paleolatitude) or the
    mean over its occurrences whose age interval contains the time (climate
    lithologies; an occurrence inside its belt counts as zero)."""
    out = {}
    tab = res["tables"].get("paleolatitude")
    if tab is not None and len(tab) and {"lat_pred", "dlat", "t_near", "pid"} <= set(tab.columns):
        off = np.sign(tab["lat_pred"].values) * tab["dlat"].values
        g = pd.DataFrame({"time": tab["t_near"].values, "pid": tab["pid"].values, "offset": off}).dropna()
        out["paleolatitude"] = g.groupby(["time", "pid"])["offset"].median().reset_index()
    tab = res["tables"].get("climate_lithology")
    c = cfg["criteria"].get("climate_lithology", {})
    if tab is not None and len(tab) and "classes" in c:
        sign = np.sign(tab["lat_pm"].values) if "lat_pm" in tab else np.sign(tab["plat"].values)
        a = tab["abs_lat"].values
        off = np.zeros(len(tab))
        for cls, lim in c["classes"].items():
            m = tab["cls"].values == cls
            if "max_ok_deg" in lim:                      # too far poleward
                off[m] = sign[m] * np.maximum(0.0, a[m] - lim["max_ok_deg"])
            else:                                        # too far equatorward
                off[m] = -sign[m] * np.maximum(0.0, lim["min_ok_deg"] - a[m])
        times = np.sort(np.unique(res["quality"]["time"].values))
        rows = []
        for lo, hi, pid, o in zip(tab["age_min"].values, tab["age_max"].values, tab["pid"].values, off):
            for t in times[(times >= lo - 1e-9) & (times <= hi + 1e-9)]:
                rows.append((t, pid, o))
        if rows:
            g = pd.DataFrame(rows, columns=["time", "pid", "offset"])
            out["climate_lithology"] = g.groupby(["time", "pid"])["offset"].mean().reset_index()
    return out


def _held(times, frames, hold):
    """Rows and frames that go together: every row is shown at each frame within `hold` Myr of its time.

    Returns the positions of the rows and, for each, the time of a frame."""
    times, frames = np.asarray(times, dtype=float), np.asarray(frames, dtype=float)
    i, j = np.nonzero(np.abs(times[:, None] - frames[None, :]) <= hold + 1e-9)
    return i, frames[j]


def signed_turns(res, frames=None, hold=HOLD_MYR["declination"]):
    """How far anticlockwise (+) or clockwise (-) of its paleomagnetic sites the model has each plate, in degrees.

    Returns {"declination": table with `time`, `pid`, `offset`}: the mean
    declination misfit of every plate at every time step at which the
    criterion judged it. With `frames`, the times of the frames of a video,
    every judged time step is entered at each frame within `hold` Myr of it,
    and a plate with several at one frame carries their mean."""
    tab = res["tables"].get("declination")
    if tab is None or not len(tab) or not {"t_near", "pid", "ddec"} <= set(tab.columns):
        return {}
    g = pd.DataFrame({"time": tab["t_near"].values.astype(float), "pid": tab["pid"].values,
                      "offset": tab["ddec"].values}).dropna()
    if frames is not None:
        i, f = _held(g["time"].values, frames, hold)
        g = g.iloc[i].assign(time=f)
    return {"declination": g.groupby(["time", "pid"])["offset"].mean().reset_index()}


def frame_data(model, cfg, t, issues_t, arrows=260, signed=None):
    """Everything a frame needs, as plain arrays, for one reconstruction time.

    `plates` is a list of (plate ID, lon, lat) outlines: the resolved plate
    polygons, or the continental polygons for a model without plate
    boundaries. `continents` are the reconstructed continental polygons,
    `boundaries` the boundary points with their type, `arrows` the velocity at
    about `arrows` evenly spread grid nodes (lon, lat, azimuth, speed in
    cm/yr), `loss` the output of `plate_loss` and `issues` the positions and
    losses of the issues by criterion. `signed`, the output of
    `signed_latitude_offsets` and `signed_turns`, adds for these criteria the
    offset of each plate at this time ({criterion: {plate ID: degrees}})."""
    snap = Snap(model, t, cfg)
    polys, pids = model.continents_at(t)
    continents = []
    for p, pid in zip(polys, pids):
        ll = p.to_lat_lon_array()
        continents.append((int(pid), ll[:, 1], ll[:, 0]))
    plates = []
    for tp in snap.plates:
        ll = tp.get_resolved_boundary().to_lat_lon_array()
        plates.append((int(tp.get_feature().get_reconstruction_plate_id()), ll[:, 1], ll[:, 0]))
    b = snap.boundaries
    g = snap.grid
    g = g[np.isfinite(g["vx"])].iloc[::max(1, len(snap.grid) // arrows)]
    r = g[["x", "y", "z"]].values
    v = g[["vx", "vy", "vz"]].values
    east = np.cross([0.0, 0.0, 1.0], r)
    east /= np.maximum(np.linalg.norm(east, axis=1), 1e-12)[:, None]
    north = np.cross(r, east)
    az = np.degrees(np.arctan2((v * east).sum(axis=1), (v * north).sum(axis=1)))
    return dict(t=float(t), plates=plates if plates else continents, continents=continents,
                rigid=not plates,
                boundaries=dict(lon=b["lon"].values, lat=b["lat"].values, ftype=b["ftype"].values.astype(str))
                if len(b) else dict(lon=np.array([]), lat=np.array([]), ftype=np.array([], dtype=str)),
                arrows=dict(lon=g["lon"].values, lat=g["lat"].values, az=az, speed=g["speed"].values),
                loss=plate_loss(issues_t),
                signed={c: {int(p): float(o) for p, o in zip(q.loc[q["time"] == t, "pid"], q.loc[q["time"] == t, "offset"])}
                        for c, q in (signed or {}).items()},
                issues={c: q[["lon", "lat", "loss"]].dropna().values for c, q in issues_t.groupby("criterion")})


def _write_segments(path, polys, values=None, top=None):
    """Write polygons as one multi-segment file for GMT, with the value of each as its z; returns the
    number of polygons written."""
    lines = []
    for pid, lon, lat in polys:
        lines.append(">" if values is None else f"> -Z{float(np.clip(values[pid], -top, top)):.4f}")
        lines.extend(f"{x:.3f} {y:.3f}" for x, y in zip(lon, lat))
    Path(path).write_text("\n".join(lines) + "\n")
    return len(polys)


def render_frame(d, crit, score, path, vmax=0.2, width_cm=FRAME_WIDTH_CM, dpi=FRAME_DPI, max_deg=None):
    """Draw one frame for one criterion with PyGMT and save it as PNG.

    Plates are filled by the score lost on them (white for none, saturating at
    `vmax`). For a latitude criterion they are filled by the signed offset in
    degrees instead (red: too far north, blue: too far south), for the
    declination criterion by the signed turn (red: anticlockwise, blue:
    clockwise of where the sites put the plate); the colours saturate at
    `max_deg` (default: 20 degrees of latitude, 40 degrees of turn) and
    plates without data stay white. `score` is the score of the
    criterion at this time, printed with the age in the corners of the frame."""
    import pygmt
    loss = d["loss"].get(crit, {})
    signed = d.get("signed", {}).get(crit)
    top_deg, signed_label = SIGNED.get(crit, SIGNED["paleolatitude"])
    max_deg = max_deg or top_deg
    fig = pygmt.Figure()
    with pygmt.config(MAP_FRAME_PEN="0.6p", FONT_ANNOT_PRIMARY="9p", FONT_LABEL="10p", MAP_GRID_PEN="0.1p,gray75",
                      MAP_ANNOT_OFFSET="3p", COLOR_NAN="white"):
        fig.basemap(region="d", projection=f"W0/{width_cm}c", frame="g30")
        if signed is None:
            pygmt.makecpt(cmap="bilbao", series=[0, vmax], reverse=True)       # white: nothing lost
        else:
            pygmt.makecpt(cmap="vik", series=[-max_deg, max_deg])
        values = loss if signed is None else signed
        top = vmax if signed is None else max_deg
        tmp = Path(path).with_suffix(".txt")
        pen = None if d["rigid"] else "0.15p,gray55"
        # plates without a value: white where the criterion scores every plate, and where it has no data
        blank = [p for p in d["plates"] if p[0] not in values]
        if _write_segments(tmp, blank):
            fig.plot(data=str(tmp), fill="white" if not d["rigid"] else "gray80", close=True, pen=pen)
        if _write_segments(tmp, [p for p in d["plates"] if p[0] in values], values, top):
            fig.plot(data=str(tmp), cmap=True, fill="+z", close=True, pen=pen)
        if not d["rigid"]:
            # data are tied to continental blocks, which carry their own plate IDs
            if _write_segments(tmp, [p for p in d["continents"] if p[0] not in values]):
                fig.plot(data=str(tmp), fill="gray55@70", close=True)
            if _write_segments(tmp, [p for p in d["continents"] if p[0] in values], values, top):
                fig.plot(data=str(tmp), cmap=True, fill="+z", close=True, pen="0.15p,gray40")
        b = d["boundaries"]
        for ftype, colour, label in BOUNDARY_STYLE:
            m = (b["ftype"] == ftype) if ftype else ~np.isin(b["ftype"], ["SubductionZone", "MidOceanRidge"])
            if m.any():
                fig.plot(x=b["lon"][m], y=b["lat"][m], style="c0.035c", fill=colour, label=f"{label}+S0.2c+N4")
        a = d["arrows"]
        if len(a["lon"]):
            length = 0.07 + 0.045 * np.minimum(a["speed"], 15.0)               # cm on the page
            fig.plot(x=a["lon"], y=a["lat"], direction=[a["az"], length], style="V0.09c+e+a45+h0.4+n0.25c",
                     pen="0.35p,black", fill="black")
        pts = d["issues"].get(crit)
        if pts is not None and len(pts):
            size = 0.08 + 0.5 * np.sqrt(np.minimum(pts[:, 2], vmax) / vmax)
            fig.plot(x=pts[:, 0], y=pts[:, 1], size=size, style="cc", fill="#F0E442", pen="0.3p,black",
                     label="Issue (size: score lost)+S0.2c")
        fig.text(position="TL", text=f"{figures.LABELS.get(crit, crit)}", font="11p,Helvetica-Bold", no_clip=True,
                 offset="0c/0.45c")
        tail = "" if score is None or not np.isfinite(score) else f"   score {score:.2f}"
        fig.text(position="TR", text=f"{d['t']:g} Ma{tail}", font="11p,Helvetica-Bold", no_clip=True,
                 offset="0c/0.45c")
        if len(b["lon"]) or (pts is not None and len(pts)):
            fig.legend(position=f"JBL+jTL+o0c/0.25c+w{0.62 * width_cm}c", box=False)
        label = "Score lost on the plate" if signed is None else signed_label
        fig.colorbar(position=f"JBR+jTR+o0c/0.35c+w{0.34 * width_cm}c/0.25c+h", frame=[f"xaf+l{label}"])
    fig.savefig(str(path), dpi=dpi)


def _init(cfg, issues, series, criteria, options, signed):
    """Set up a worker: its own plate model and the tables of the run."""
    from .model import PlateModel
    _W.update(cfg=cfg, model=PlateModel(cfg), issues=issues, series=series, criteria=criteria, options=options,
              signed=signed,
              path=Path(tempfile.gettempdir()) / f"plateqc_frame_{os.getpid()}.png")


def _frames(t):
    """PNG images of all requested criteria for one time, as bytes."""
    it = _W["issues"]
    d = frame_data(_W["model"], _W["cfg"], t, it[it["time"] == t], signed=_W["signed"])
    out = {}
    for crit in _W["criteria"]:
        render_frame(d, crit, _W["series"].get((crit, float(t))), _W["path"], **_W["options"])
        out[crit] = _W["path"].read_bytes()
    return float(t), out


def _encoder(target, fps, size=None):
    """An ffmpeg process that turns PNG images on its standard input into an MP4 file.

    Every image is placed near the top left of a white canvas of `size`
    (width, height) pixels; an image larger than the canvas is reduced to fit."""
    w, h = size or canvas()
    fit = (f"scale={w}:{h}:force_original_aspect_ratio=decrease,"
           f"pad={w}:{h}:min(8\\,ow-iw):min(4\\,oh-ih):color=white")
    return subprocess.Popen(
        ["ffmpeg", "-y", "-loglevel", "error", "-f", "image2pipe", "-framerate", str(fps), "-c:v", "png", "-i", "-",
         "-vf", fit, "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "20", str(target)], stdin=subprocess.PIPE)


def make_videos(folder, criteria=None, step=None, fps=8, nproc=1, vmax=0.2, log=print, source=None):
    """Write `videos/<criterion>.mp4` for a finished run and return the folder of the videos.

    `criteria` restricts the videos to the named criteria (default: every
    criterion of the run that reported an issue); `step` is the spacing of the
    frames in Myr (default: the step of the run); `fps` the frame rate.
    `source`, used for testing, is a function `t -> frame data` that replaces
    the plate model."""
    if shutil.which("ffmpeg") is None:
        raise RuntimeError("ffmpeg is not installed or not on the PATH; it is needed to write the videos")
    try:
        import pygmt  # noqa: F401
    except Exception as exc:
        raise RuntimeError(f"PyGMT cannot be used ({exc}); it is needed to draw the frames") from exc
    folder = Path(folder).expanduser().resolve()
    if source is None:
        from . import report
        res, cfg, _ = report.load_results(folder)
    else:
        res, cfg, _ = source("load")
    issues = res["issues"][["time", "criterion", "loss", "lon", "lat", "plate_a_id", "plate_b_id"]]
    have = [c for c in res["criteria"]["criterion"] if (issues["criterion"] == c).any()]
    criteria = [c for c in (criteria or have) if c in have]
    if not criteria:
        raise ValueError("none of the requested criteria reported an issue in this run")
    times = np.sort(np.unique(res["quality"]["time"].values))[::-1]             # oldest first
    if step:
        times = times[np.isclose((times - times.min()) / float(step), np.round((times - times.min()) / float(step)))]
    series = {(r.criterion, float(r.time)): float(r.score) for r in res["series"].itertuples()}
    for c, hold in HOLD_MYR.items():                 # few judged time steps: each stays on screen for a while
        if c in criteria:
            m = (issues["criterion"] == c).values
            i, f = _held(issues.loc[m, "time"].values, times, hold)
            issues = pd.concat([issues[~m], issues[m].iloc[i].assign(time=f)], ignore_index=True)
            sc = res["series"][(res["series"]["criterion"] == c) & res["series"]["score"].notna()]
            i, f = _held(sc["time"].values, times, hold)
            mean = pd.Series(sc["score"].values[i]).groupby(f).mean()
            series.update({(c, float(t)): float(v) for t, v in mean.items()})
    out = folder / "videos"
    out.mkdir(exist_ok=True)
    enc = {c: _encoder(out / f"{c}.mp4", fps) for c in criteria}
    options = dict(vmax=vmax)
    signed = {**signed_latitude_offsets(res, cfg), **signed_turns(res, times)} if source is None else {}
    log(f"plateqc video: {len(criteria)} criteria, {len(times)} frames each ({times.max():g}-{times.min():g} Ma)")
    try:
        if source is not None:
            _W.update(criteria=criteria, series=series, options=options,
                      path=Path(tempfile.gettempdir()) / f"plateqc_frame_{os.getpid()}.png")
            stream = (_render_from(source, t) for t in times)
        elif nproc > 1:
            pool = mp.get_context("spawn").Pool(nproc, initializer=_init,
                                                initargs=(cfg, issues, series, criteria, options, signed))
            stream = pool.imap(_frames, list(times), chunksize=1)
        else:
            _init(cfg, issues, series, criteria, options, signed)
            stream = map(_frames, times)
        for k, (t, frames) in enumerate(stream):
            for c in criteria:
                enc[c].stdin.write(frames[c])
            if (k + 1) % max(1, len(times) // 10) == 0:
                log(f"  {k + 1}/{len(times)} frames")
    finally:
        for c, p in enc.items():
            p.stdin.close()
            p.wait()
    log(f"  videos written to {out}")
    return out


def _render_from(source, t):
    """Frames of one time from frame data supplied by `source` instead of a plate model."""
    d = source(t)
    out = {}
    for crit in _W["criteria"]:
        render_frame(d, crit, _W["series"].get((crit, float(t))), _W["path"], **_W["options"])
        out[crit] = _W["path"].read_bytes()
    return float(t), out
