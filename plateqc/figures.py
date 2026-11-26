"""Figures of a QC run.

House rules enforced here rather than by eye: no figure titles (the
description belongs in the caption; artwork carries only panel letters, axis
labels and data identifiers), lettering never smaller than
`figures.min_font_pt` at final size, and every figure is checked for
overlapping or clipped text before it is saved (`check_text`).
"""
from __future__ import annotations

import string
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402

from .snapshot import Snap  # noqa: E402

MM = 1.0 / 25.4

LABELS = {
    "topology": "Topology", "boundary_kinematics": "Boundary kinematics",
    "paleolatitude": "Paleolatitude", "declination": "Declination", "plate_speed": "Plate speed",
    "boundary_rates": "Boundary rates", "arc_magmatism": "Arc magmatism",
    "net_rotation": "Net rotation", "trench_migration": "Trench migration",
    "arc_zircon": "Igneous zircon", "metamorphism": "Metamorphism",
    "kinematic_continuity": "Kinematic continuity", "climate_lithology": "Climate lithologies",
    "ophiolites": "Ophiolites", "continental_overlap": "Continental overlap",
    "crust_on_plate": "Crust on its plate",
    "hotspot_tracks": "Hot-spot tracks", "seafloor_spreading": "Seafloor spreading",
    "detrital_zircon": "Detrital zircon", "driving_forces": "Driving forces",
}
# Okabe-Ito palette (colour-blind safe), one colour per criterion
COLOURS = {
    "topology": "#000000", "boundary_kinematics": "#D55E00", "paleolatitude": "#0072B2", "declination": "#6A51A3",
    "plate_speed": "#CC79A7", "boundary_rates": "#E69F00", "arc_magmatism": "#009E73",
    "net_rotation": "#999999", "trench_migration": "#56B4E9", "arc_zircon": "#F0E442",
    "metamorphism": "#8C510A", "kinematic_continuity": "#7B3294", "climate_lithology": "#35978F",
    "ophiolites": "#C2A5CF", "continental_overlap": "#4D4D4D", "crust_on_plate": "#E7298A", "hotspot_tracks": "#B2182B",
    "seafloor_spreading": "#2166AC", "detrital_zircon": "#B8860B", "driving_forces": "#66A61E",
}


def style(cfg):
    """Matplotlib settings shared by all figures: font sizes from the configuration, embedded TrueType
    fonts, line widths."""
    f = cfg["figures"]
    plt.rcParams.update({
        "font.size": f["font_pt"], "axes.labelsize": f["font_pt"], "axes.titlesize": f["font_pt"],
        "xtick.labelsize": f["min_font_pt"], "ytick.labelsize": f["min_font_pt"],
        "legend.fontsize": f["min_font_pt"], "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"], "axes.linewidth": 0.6,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6, "lines.linewidth": 1.0,
        "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": f["dpi"], "figure.dpi": 100,
    })


def check_text(fig, min_pt):
    """List lettering problems of a figure: overlaps, clipping, undersized text."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    fig_box = fig.get_window_extent(renderer)
    # tick labels whose tick lies outside the axis range exist as objects but are never drawn
    hidden = set()
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            lo, hi = sorted(axis.get_view_interval())
            tol = 1e-9 * max(1.0, abs(hi - lo))
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                if tick.get_loc() < lo - tol or tick.get_loc() > hi + tol:
                    hidden.update((id(tick.label1), id(tick.label2)))
    items = []
    for t in fig.findobj(matplotlib.text.Text):
        if not t.get_visible() or not t.get_text().strip() or id(t) in hidden:
            continue
        try:
            bb = t.get_window_extent(renderer)
        except Exception:
            continue
        if bb.width <= 0 or bb.height <= 0:
            continue
        if bb.x1 < fig_box.x0 or bb.x0 > fig_box.x1 or bb.y1 < fig_box.y0 or bb.y0 > fig_box.y1:
            continue                       # entirely off the canvas: not drawn
        ax = t.axes
        if ax is not None and t.get_clip_on() and not ax.get_window_extent(renderer).overlaps(bb):
            continue                       # clipped away by its axes
        items.append((t, bb))
    problems = []
    for t, bb in items:
        if t.get_fontsize() < min_pt - 1e-6:
            problems.append(f"text '{t.get_text()[:30]}' is {t.get_fontsize():.1f} pt (< {min_pt} pt)")
        if (bb.x0 < fig_box.x0 - 1 or bb.x1 > fig_box.x1 + 1 or bb.y0 < fig_box.y0 - 1
                or bb.y1 > fig_box.y1 + 1):
            problems.append(f"text '{t.get_text()[:30]}' extends beyond the figure")
        ax = t.axes
        if ax is not None and t.get_transform() == ax.transAxes:
            x, y = t.get_position()
            ab = ax.get_window_extent(renderer)
            if 0 <= x <= 1 and 0 <= y <= 1 and (bb.x0 < ab.x0 - 1 or bb.x1 > ab.x1 + 1
                                                or bb.y0 < ab.y0 - 1 or bb.y1 > ab.y1 + 1):
                problems.append(f"text '{t.get_text()[:30]}' extends beyond its panel")
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            a, b = items[i][1], items[j][1]
            w = min(a.x1, b.x1) - max(a.x0, b.x0)
            h = min(a.y1, b.y1) - max(a.y0, b.y0)
            if w > 1.0 and h > 1.0:
                problems.append(f"text '{items[i][0].get_text()[:30]}' overlaps "
                                f"'{items[j][0].get_text()[:30]}'")
    return problems


def smallest_font(fig):
    """Size in points of the smallest piece of text drawn in a figure (None if it has none)."""
    fig.canvas.draw()
    sizes = [t.get_fontsize() for t in fig.findobj(matplotlib.text.Text) if t.get_visible() and t.get_text().strip()]
    return min(sizes) if sizes else None


_CHECKS = []                 # the check of every figure saved in this process, for write_checks


def _save(fig, outdir, name, cfg, log):
    """Check the lettering, save the figure in every configured format and close it; returns (first
    path, lettering problems). The check (size at final width, resolution, smallest lettering, problems) is
    kept for write_checks, which puts it into figures_check.csv beside the figures."""
    problems = check_text(fig, cfg["figures"]["min_font_pt"])
    small = smallest_font(fig)
    paths = []
    for ext in cfg["figures"]["format"]:
        p = Path(outdir) / f"{name}.{ext}"
        fig.savefig(p, bbox_inches=None)
        paths.append(p)
    _CHECKS.append({"folder": str(Path(outdir).resolve()), "figure": name,
                    "width_mm": round(fig.get_figwidth() * 25.4, 1), "height_mm": round(fig.get_figheight() * 25.4, 1),
                    "dpi": float(cfg["figures"]["dpi"]), "min_font_pt": float(cfg["figures"]["min_font_pt"]),
                    "smallest_font_pt": None if small is None else round(float(small), 2), "problems": "; ".join(problems)})
    plt.close(fig)
    for msg in problems:
        log(f"  FIGURE CHECK {name}: {msg}")
    return paths[0], problems


def write_checks(outdir, extra=()):
    """Write figures_check.csv in `outdir`: one row per figure saved there in this process (and `extra`, rows of
    figures copied in from elsewhere), merged with the rows already in the file for other figures."""
    folder = Path(outdir).resolve()
    rows = [dict(r) for r in _CHECKS if r["folder"] == str(folder)] + [dict(r) for r in extra]
    for r in rows:
        r.pop("folder", None)
    path = folder / "figures_check.csv"
    old = pd.read_csv(path) if path.exists() else pd.DataFrame(columns=["figure"])
    new = pd.DataFrame(rows)
    if len(new):
        old = old[~old["figure"].isin(new["figure"])]
    pd.concat([old, new], ignore_index=True).to_csv(path, index=False)
    return path


def read_check(png):
    """The row of figures_check.csv for one figure file, or None."""
    png = Path(png)
    path = png.parent / "figures_check.csv"
    if not path.exists():
        return None
    t = pd.read_csv(path)
    t = t[t["figure"] == png.stem]
    return None if t.empty else t.iloc[-1].to_dict()


def _letter(ax, k, extra="", x=0.008, **kw):
    """Bold panel letter in the upper left corner of a panel, optionally followed by a short identifier.
    `x` is its position in panel widths; narrow panels need more than the default."""
    ax.text(x, 0.97, f"{string.ascii_lowercase[k]}{extra}", transform=ax.transAxes, va="top",
            ha="left", fontweight="bold", **kw)


def _time_axis(ax, times, label=True):
    """Time axis with the oldest time on the left."""
    ax.set_xlim(times.max(), times.min())
    if label:
        ax.set_xlabel("Age (Ma)")


# ----------------------------------------------------------------- quality timeline
def quality_timeline(res, cfg, outdir, log=print):
    """Figure: quality factor and its components, heat map of the windowed criterion scores, quality
    lost per criterion."""
    q, crit, times = res["quality"], res["criteria"], res["times"]
    names = list(crit["criterion"])
    w = cfg["figures"]["width_mm"] * MM
    fig, axes = plt.subplots(3, 1, figsize=(w, 0.9 * w), sharex=True,
                             gridspec_kw=dict(height_ratios=[1.0, 1.25, 1.0], hspace=0.09,
                                              left=0.19, right=0.91, top=0.985, bottom=0.075))
    ax = axes[0]
    ax.plot(q["time"], q["coverage"], color="0.6", lw=0.8, ls=":", label="Weight in use")
    ax.plot(q["time"], q["Q_internal"], color="#D55E00", lw=0.7, label="Internal consistency")
    ax.plot(q["time"], q["Q_data"], color="#0072B2", lw=0.7, label="Observations")
    ax.plot(q["time"], q["Q"], color="k", lw=1.4, label="Quality factor Q")
    ax.set_ylim(0, 1.02)
    ax.set_ylabel("Quality (0-1)")
    ax.legend(loc="lower center", ncol=4, frameon=False, handlelength=1.4, columnspacing=1.2)
    _letter(ax, 0)

    ax = axes[1]
    M = np.array([q[f"s_{n}"].values for n in names])
    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad("0.93")
    step = float(cfg["time"]["step"])
    im = ax.imshow(np.ma.masked_invalid(M), aspect="auto", cmap=cmap, vmin=0, vmax=1,
                   interpolation="nearest",
                   extent=[times.min() - step / 2, times.max() + step / 2, len(names) - 0.5, -0.5])
    ax.set_yticks(range(len(names)))
    ax.set_yticklabels([LABELS.get(n, n) + ("" if s else " *") for n, s in zip(names, crit["scored"])])
    ax.tick_params(axis="y", length=0)
    cax = fig.add_axes([0.925, ax.get_position().y0, 0.012, ax.get_position().height])
    fig.colorbar(im, cax=cax, label="Score")
    _letter(ax, 1, color="w")

    ax = axes[2]
    scored = [n for n in names if f"loss_{n}" in q]
    stack = np.array([q[f"loss_{n}"].values for n in scored])
    ax.stackplot(q["time"], stack, colors=[COLOURS.get(n, "0.5") for n in scored],
                 labels=[LABELS.get(n, n) for n in scored], lw=0)
    ax.set_ylabel("Quality lost (1 - Q)")
    ax.set_ylim(0, max(0.05, float(np.nanmax(stack.sum(axis=0))) * 1.45))
    ax.legend(loc="upper left", bbox_to_anchor=(0.035, 1.0), ncol=4, frameon=False, handlelength=1.0, columnspacing=1.0)
    _letter(ax, 2)
    _time_axis(ax, times)
    return _save(fig, outdir, "quality_timeline", cfg, log)


# -------------------------------------------------------------------- criteria panels
def criteria_panels(res, cfg, outdir, log=print):
    """Figure: one panel per criterion with the score at each time, its moving-window mean and, for
    data criteria, the number of independent data."""
    q, crit, times, series = res["quality"], res["criteria"], res["times"], res["series"]
    names = list(crit["criterion"])
    ncol = 2
    nrow = int(np.ceil(len(names) / ncol))
    w = cfg["figures"]["width_mm"] * MM
    high = min(0.24, 1.2 / nrow)               # the figure stays within one page however many criteria
    fig, axes = plt.subplots(nrow, ncol, figsize=(w, high * w * nrow), sharex=True, squeeze=False,
                             gridspec_kw=dict(hspace=0.14, wspace=0.34, left=0.075, right=0.925,
                                              top=0.99, bottom=0.07))
    for k, name in enumerate(names):
        ax = axes[k // ncol][k % ncol]
        s = series[series["criterion"] == name].sort_values("time")
        ax.plot(s["time"], s["score"], color="0.7", lw=0.5)
        ax.plot(q["time"], q[f"s_{name}"], color=COLOURS.get(name, "k"), lw=1.2)
        ax.set_ylim(-0.03, 1.19)
        ax.set_yticks([0, 0.5, 1])
        if k % ncol == 0:
            ax.set_ylabel("Score")
        r = crit[crit["criterion"] == name].iloc[0]
        tag = f"  {LABELS.get(name, name)} (rank {r['rank']:g}{'' if r['scored'] else ', not scored'})"
        _letter(ax, k, tag)
        if r["data"]:
            ax2 = ax.twinx()
            ax2.bar(s["time"], s["n"], width=float(cfg["time"]["step"]), color="0.85", lw=0, zorder=0)
            ax2.set_ylim(0, max(1.0, float(s["n"].max() if len(s) else 1)) * 2.6)
            ax2.set_ylabel("Data")
            ax.set_zorder(ax2.get_zorder() + 1)
            ax.patch.set_visible(False)
        _time_axis(ax, times, label=(k // ncol == nrow - 1) or (k + ncol >= len(names)))
        if k + ncol >= len(names):
            ax.tick_params(labelbottom=True)
    for k in range(len(names), nrow * ncol):
        axes[k // ncol][k % ncol].set_visible(False)
    return _save(fig, outdir, "criteria_scores", cfg, log)


# --------------------------------------------------------------------- paleolatitude
def paleolat_bins(times, window):
    """Edges of the time bins of the paleolatitude summaries (about 36 bins over the range)."""
    span = float(times.max() - times.min())
    width = max(float(window), np.ceil(span / 36.0 / 10.0) * 10.0)
    return np.arange(float(times.min()), float(times.max()) + width, width)


def paleolatitude(res, cfg, outdir, log=print):
    """Figure: modelled against observed paleolatitude, misfit through time, and signed misfit by plate
    and time."""
    tab = res["tables"].get("paleolatitude")
    if tab is None or not len(tab):
        return None, []
    times = res["times"]
    w = cfg["figures"]["width_mm"] * MM
    fig = plt.figure(figsize=(w, 1.02 * w))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.55], wspace=0.22, left=0.075, right=0.985,
                          top=0.985, bottom=0.6)
    gs2 = fig.add_gridspec(1, 1, left=0.3, right=0.9, top=0.53, bottom=0.065)
    # a: model against observed paleolatitude
    ax = fig.add_subplot(gs[0, 0])
    sc = ax.scatter(np.abs(tab["lat_obs"]), np.abs(tab["lat_pred"]), c=tab["age"], s=3, lw=0,
                    cmap="cividis_r", alpha=0.7, rasterized=True)
    ax.plot([0, 90], [0, 90], color="k", lw=0.6)
    ax.set_xlim(0, 90)
    ax.set_ylim(0, 90)
    ax.set_xticks([0, 30, 60, 90])
    ax.set_yticks([0, 30, 60, 90])
    ax.set_aspect("equal")
    ax.set_xlabel("Paleolatitude from pole (deg)")
    ax.set_ylabel("Paleolatitude in model (deg)")
    cax = ax.inset_axes([0.6, 0.1, 0.34, 0.035])
    cb = fig.colorbar(sc, cax=cax, orientation="horizontal")
    cb.set_label("Age (Ma)", labelpad=1)
    cb.set_ticks([float(tab["age"].min().round()), float(tab["age"].max().round())])
    _letter(ax, 0)

    # b: misfit through time
    ax = fig.add_subplot(gs[0, 1])
    edges = paleolat_bins(times, cfg["window_myr"])
    mid = 0.5 * (edges[:-1] + edges[1:])
    b = np.digitize(tab["age"].values, edges) - 1
    ok = (b >= 0) & (b < len(mid))
    g = tab[ok].assign(_b=b[ok]).groupby("_b")
    med, q25, q75 = g["misfit"].median(), g["misfit"].quantile(0.25), g["misfit"].quantile(0.75)
    a95 = g["a95"].median()
    cnt = g["misfit"].size()
    keep = cnt[cnt >= 3].index
    ax.scatter(tab["age"], tab["misfit"], s=1.5, color="0.75", lw=0, rasterized=True)
    ax.fill_between(mid[keep], q25[keep], q75[keep], color="#0072B2", alpha=0.25, lw=0,
                    label="Interquartile range")
    ax.plot(mid[keep], med[keep], color="#0072B2", lw=1.3, label="Median misfit")
    ax.plot(mid[keep], a95[keep], color="k", lw=0.8, ls="--", label="Median A95")
    ax.set_ylim(0, 62)
    ax.set_ylabel("Paleolatitude misfit (deg)")
    ax.legend(loc="upper right", ncol=3, frameon=False, handlelength=1.5, columnspacing=1.0)
    _time_axis(ax, times)
    _letter(ax, 1)

    # c: signed difference by plate and time
    ax = fig.add_subplot(gs2[0, 0])
    nplates = int(cfg["figures"].get("paleolatitude_plates", 14))
    top = tab.groupby("pid").size().sort_values(ascending=False).head(nplates).index
    M = np.full((len(top), len(mid)), np.nan)
    for i, pid in enumerate(top):
        sub = tab[tab["pid"] == pid]
        bb = np.digitize(sub["age"].values, edges) - 1
        for j in np.unique(bb[(bb >= 0) & (bb < len(mid))]):
            M[i, j] = np.median(sub["dlat"].values[bb == j])
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("0.93")
    im = ax.imshow(np.ma.masked_invalid(M), aspect="auto", cmap=cmap, vmin=-30, vmax=30,
                   interpolation="nearest", extent=[edges[0], edges[-1], len(top) - 0.5, -0.5])
    names = [str(res["model"].plate_name(pid))[:26] for pid in top]
    ax.set_yticks(range(len(top)))
    ax.set_yticklabels([f"{n} ({int(pid)})" for n, pid in zip(names, top)])
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(edges[-1], edges[0])
    ax.set_xlabel("Age (Ma)")
    box = ax.get_position()
    cax = fig.add_axes([0.915, box.y0, 0.014, box.height])
    cb = fig.colorbar(im, cax=cax, extend="both")
    cb.set_label("Model minus observed |latitude| (deg)")
    cb.set_ticks([-30, -15, 0, 15, 30])
    ax.text(0.008, 0.985, "c", transform=ax.transAxes, va="top", ha="left", fontweight="bold")
    return _save(fig, outdir, "paleolatitude", cfg, log)


# ------------------------------------------------------------------ kinematic summary
def kinematic_summary(res, cfg, outdir, log=print):
    """Figure: kinematic state of the model through time.

    Speeds, net rotation, trench motion, boundary rates and lengths, coverage
    errors and velocity jumps; panels without data (for example the boundary
    panels of a rotation-only model) are left out."""
    m, times = res["metrics"], res["times"]

    def get(c, metric):
        """Time series of one metric of one criterion from the long metrics table."""
        s = m[(m["criterion"] == c) & (m["metric"] == metric)].sort_values("time")
        return s["time"].values, pd.to_numeric(s["value"], errors="coerce").values

    panels = [
        ("RMS speed\n(cm/yr)", [("plate_speed", "rms_global", "Global", "k"),
                               ("plate_speed", "rms_continental", "Continental", "#D55E00"),
                               ("plate_speed", "fastest_plate_rms", "Fastest plate", "0.65")]),
        ("Net rotation\n(deg/Myr)", [("net_rotation", "net_rotation_deg_myr", "Net rotation", "k")]),
        ("Trench motion\n(cm/yr)", [("trench_migration", "trench_p95", "95th percentile", "0.65"),
                                   ("trench_migration", "trench_median", "Median", "k"),
                                   ("trench_migration", "trench_p05", "5th percentile", "#56B4E9")]),
        ("Boundary rate\n(cm/yr)", [("boundary_rates", "spreading_p95", "Spreading, 95th pct.", "#E69F00"),
                                   ("boundary_rates", "spreading_median", "Spreading, median", "#D55E00"),
                                   ("boundary_rates", "convergence_median", "Convergence, median", "#0072B2")]),
        ("Boundary length\n(1000 km)", [("boundary_rates", "ridge_length_km", "Spreading ridges", "#D55E00"),
                                       ("boundary_rates", "trench_length_km", "Subduction zones", "#0072B2")]),
        ("Coverage error\n(%)", [("topology", "overlap_pct", "Overlaps", "#D55E00"),
                                ("topology", "gap_pct", "Gaps", "#0072B2")]),
        ("Velocity jump\n(cm/yr)", [("kinematic_continuity", "jump_p95", "95th percentile", "0.65"),
                                    ("kinematic_continuity", "jump_p50", "Median", "k")]),
    ]
    panels = [pn for pn in panels if any(len(get(c, mt)[0]) for c, mt, _, _ in pn[1])]
    w = cfg["figures"]["width_mm"] * MM
    fig, axes = plt.subplots(len(panels), 1, figsize=(w, min(0.2, 1.2 / len(panels)) * w * len(panels)),
                             sharex=True,
                             squeeze=False,
                             gridspec_kw=dict(hspace=0.22, left=0.11, right=0.985, top=0.99,
                                              bottom=min(0.3, 0.42 / len(panels))))
    axes = axes[:, 0]
    for k, (ylabel, lines) in enumerate(panels):
        ax = axes[k]
        top = 0.0
        for c, metric, label, colour in lines:
            t, v = get(c, metric)
            if "length" in metric:
                v = v / 1000.0
            if len(t):
                ax.plot(t, v, color=colour, lw=0.9, label=label)
                if np.isfinite(v).any():
                    top = max(top, float(np.nanmax(v)))
        ax.set_ylabel(ylabel)
        lo = ax.get_ylim()[0]
        ax.set_ylim(min(lo, 0), top * 1.5 if top > 0 else 1)
        ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4))
        ax.legend(loc="upper right", ncol=len(lines), frameon=False, handlelength=1.4)
        _letter(ax, k)
    _time_axis(axes[-1], times)
    fig.align_ylabels(axes)
    return _save(fig, outdir, "kinematic_diagnostics", cfg, log)


# -------------------------------------------------------- paleomagnetic frame diagnostics
def paleomag_frame(res, cfg, outdir, log=print):
    """Figure: offset of the global mean pole from the spin axis with its A95, and median misfit with
    and without that offset."""
    fr = res.get("paleomag", {}).get("frame")
    if fr is None or not len(fr):
        return None, []
    times = res["times"]
    fr = fr.sort_values("time")
    w = cfg["figures"]["width_mm"] * MM
    fig, axes = plt.subplots(2, 1, figsize=(w, 0.5 * w), sharex=True,
                             gridspec_kw=dict(hspace=0.12, left=0.085, right=0.985, top=0.985, bottom=0.13))
    ax = axes[0]
    ax.fill_between(fr["time"], 0, fr["a95"], color="0.85", lw=0, label="A95 of the global mean pole")
    ax.plot(fr["time"], fr["offset_deg"], color="k", lw=0.9, label="Offset from the spin axis")
    sig = fr[fr["significant"].astype(bool)]
    ax.plot(sig["time"], sig["offset_deg"], ls="", marker="o", ms=2.6, color="#D55E00",
            label="Offset larger than A95")
    ax.set_ylabel("Angle (deg)")
    ax.set_ylim(0, max(10.0, float(np.nanmax(np.r_[fr["offset_deg"], fr["a95"]])) * 1.45))
    ax.legend(loc="upper right", ncol=3, frameon=False, handlelength=1.4, columnspacing=1.2)
    _letter(ax, 0)
    ax = axes[1]
    ax.plot(fr["time"], fr["misfit_median_deg"], color="0.55", lw=0.9, label="As modelled")
    ax.plot(fr["time"], fr["misfit_median_frame_corrected_deg"], color="#0072B2", lw=0.9,
            label="Global mean pole taken as the spin axis")
    ax.set_ylabel("Median misfit (deg)")
    ax.set_ylim(0, max(10.0, float(np.nanmax(np.r_[fr["misfit_median_deg"],
                                                    fr["misfit_median_frame_corrected_deg"]])) * 1.45))
    ax.legend(loc="upper right", ncol=2, frameon=False, handlelength=1.4, columnspacing=1.2)
    _letter(ax, 1)
    _time_axis(ax, times)
    fig.align_ylabels(axes)
    return _save(fig, outdir, "paleomag_frame", cfg, log)


# ------------------------------------------------------------ climate-sensitive lithologies
def climate_lithology(res, cfg, outdir, log=print):
    """Figure: absolute paleolatitude of the climate-sensitive lithologies against age, one panel per
    class, with the limits of its belt."""
    tab = res["tables"].get("climate_lithology")
    c = cfg["criteria"].get("climate_lithology")
    if tab is None or not len(tab) or c is None:
        return None, []
    times = res["times"]
    panels = [(k, v) for k, v in c["classes"].items() if (tab["cls"] == k).any()]
    names = {"arid": "Evaporites, calcretes", "cold": "Glacial deposits", "warm_humid": "Bauxites, laterites",
             "warm_marine": "Carbonate platforms"}
    w = cfg["figures"]["width_mm"] * MM
    fig, axes = plt.subplots(len(panels), 1, figsize=(w, 0.23 * w * len(panels) + 0.04 * w), sharex=True,
                             squeeze=False, gridspec_kw=dict(hspace=0.1, left=0.085, right=0.985, top=0.985,
                                                             bottom=0.075 / (0.23 * len(panels) + 0.04)))
    axes = axes[:, 0]
    for k, (cls, lim) in enumerate(panels):
        ax = axes[k]
        g = tab[tab["cls"] == cls]
        good = g["p"] >= 1
        ax.scatter(g.loc[good, "t_best"], g.loc[good, "abs_lat"], s=2.5, color="0.6", lw=0, rasterized=True)
        ax.scatter(g.loc[~good, "t_best"], g.loc[~good, "abs_lat"], s=5, color="#D55E00", lw=0,
                   rasterized=True)
        if "max_ok_deg" in lim:
            ax.axhspan(lim["max_ok_deg"], 90, color="#D55E00", alpha=0.08, lw=0)
            ax.axhline(lim["max_ok_deg"], color="k", lw=0.6, ls="--")
            ax.axhline(lim["max_bad_deg"], color="k", lw=0.6, ls=":")
        else:
            ax.axhspan(0, lim["min_ok_deg"], color="#D55E00", alpha=0.08, lw=0)
            ax.axhline(lim["min_ok_deg"], color="k", lw=0.6, ls="--")
            ax.axhline(lim["min_bad_deg"], color="k", lw=0.6, ls=":")
        ax.set_ylim(0, 105)
        ax.set_yticks([0, 30, 60, 90])
        ax.set_ylabel("|Paleolatitude| (deg)")
        _letter(ax, k, f"  {names.get(cls, cls)}")
    _time_axis(axes[-1], times)
    hi = float(min(times.max(), np.ceil(tab["age_max"].max() / 10.0) * 10.0))
    axes[-1].set_xlim(hi, times.min())
    fig.align_ylabels(axes)
    return _save(fig, outdir, "climate_lithology", cfg, log)


# ------------------------------------------------------------------ mantle reference frame
def hotspot_tracks(res, cfg, outdir, log=print):
    """Figure: distance of every volcanic province from its hot spot at the time it erupted, against
    age, one panel per class, with the tolerated and the failing distance; both grow with age by the
    allowance for hot-spot motion."""
    tab = res["tables"].get("hotspot_tracks")
    c = cfg["criteria"].get("hotspot_tracks")
    if tab is None or not len(tab) or c is None:
        return None, []
    times = res["times"]
    panels = [(k, v) for k, v in c["classes"].items() if (tab["cls"] == k).any()]
    names = {"trail": "Volcanic chains (plume tail)", "lip": "Flood basalts and plateaus (plume head)"}
    w = cfg["figures"]["width_mm"] * MM
    fig, axes = plt.subplots(len(panels), 1, figsize=(w, 0.25 * w * len(panels) + 0.04 * w), sharex=True,
                             squeeze=False, gridspec_kw=dict(hspace=0.1, left=0.085, right=0.985, top=0.985,
                                                             bottom=0.075 / (0.25 * len(panels) + 0.04)))
    axes = axes[:, 0]
    hi = float(min(times.max(), np.ceil(tab["age"].max() / 10.0) * 10.0 + 5.0))
    age = np.array([0.0, hi])
    drift = 10.0 * float(c.get("drift_cm_yr", 0.0)) * age            # km a hot spot may have moved
    for k, (cls, lim) in enumerate(panels):
        ax = axes[k]
        g = tab[tab["cls"] == cls]
        good = g["p"] >= 1
        top = max(1.25 * float(lim["bad_km"] + drift[-1]), 1.3 * float(g["dist"].max()))
        ax.fill_between(age, lim["ok_km"] + drift, top, color="#D55E00", alpha=0.08, lw=0)
        ax.scatter(g.loc[good, "age"], g.loc[good, "dist"], s=5, color="0.55", lw=0, rasterized=True)
        ax.scatter(g.loc[~good, "age"], g.loc[~good, "dist"], s=8, color="#D55E00", lw=0, rasterized=True)
        ax.plot(age, lim["ok_km"] + drift, color="k", lw=0.6, ls="--")
        ax.plot(age, lim["bad_km"] + drift, color="k", lw=0.6, ls=":")
        ax.set_ylim(0, top)
        ax.set_ylabel("Distance to hot spot (km)")
        _letter(ax, k, f"  {names.get(cls, cls)}")
    _time_axis(axes[-1], times)
    axes[-1].set_xlim(hi, times.min())
    fig.align_ylabels(axes)
    return _save(fig, outdir, "hotspot_tracks", cfg, log)


def slab_tomography(res, cfg, outdir, log=print):
    """Figure: seismic velocity anomaly beneath the trenches of the model, (a) against the angle by
    which the model is turned about the spin axis, (b) per depth for the model and its turned copies."""
    mt = res.get("mantle", {})
    summ, curves = mt.get("slab_tomography"), mt.get("slab_tomography_shifts")
    if summ is None or curves is None or not len(summ) or not len(curves):
        return None, []
    w = cfg["figures"]["width_mm"] * MM
    fig, axes = plt.subplots(1, 2, figsize=(w, 0.38 * w),
                             gridspec_kw=dict(wspace=0.24, left=0.085, right=0.985, top=0.97, bottom=0.16))
    ax = axes[0]
    for name, g in curves.groupby("slice", sort=False):
        g = g.sort_values("shift_deg")
        if name == "all":
            ax.plot(g["shift_deg"], g["anomaly"], color="k", lw=1.6, zorder=3, label="All depths")
            ax.plot(0, float(g.loc[g["shift_deg"] == 0, "anomaly"].iloc[0]), "o", ms=5, mfc="#D55E00",
                    mec="k", mew=0.5, zorder=4, label="Model as it is")
        else:
            ax.plot(g["shift_deg"], g["anomaly"], color="0.7", lw=0.6, zorder=1)
    ax.plot([], [], color="0.7", lw=0.6, label="Single depth")
    ax.axvline(0, color="k", lw=0.5, ls=":")
    ax.axhline(0, color="k", lw=0.4)
    ax.set_xlim(-180, 180)
    ax.set_xticks(np.arange(-180, 181, 60))
    lo, hi = float(curves["anomaly"].min()), float(curves["anomaly"].max())
    ax.set_ylim(lo - 0.08 * (hi - lo), hi + 0.42 * (hi - lo))
    ax.set_xlabel("Model turned eastward by (deg)")
    ax.set_ylabel("Anomaly beneath trenches (RMS)")
    ax.legend(loc="upper right", ncol=1, frameon=False, handlelength=1.6)
    _letter(ax, 0, x=0.02)
    ax = axes[1]
    s = summ[summ["slice"] != "all"]
    ax.errorbar(s["depth_km"], s["shifted_mean"], yerr=s["shifted_sd"], fmt="s", ms=3.5, color="0.55",
                ecolor="0.55", elinewidth=0.9, capsize=2, label="Turned copies (mean, s.d.)")
    ax.plot(s["depth_km"], s["anomaly"], "o", ms=5, mfc="#D55E00", mec="k", mew=0.5, label="Model as it is")
    ax.axhline(0, color="k", lw=0.4)
    lo = float(min((s["shifted_mean"] - s["shifted_sd"]).min(), s["anomaly"].min()))
    hi = float(max((s["shifted_mean"] + s["shifted_sd"]).max(), s["anomaly"].max()))
    ax.set_ylim(lo - 0.08 * (hi - lo), hi + 0.42 * (hi - lo))
    ax.set_xlabel("Depth (km)")
    ax.set_ylabel("Anomaly beneath trenches (RMS)")
    ax.legend(loc="upper right", ncol=1, frameon=False, handlelength=1.6)
    _letter(ax, 1, x=0.02)
    return _save(fig, outdir, "slab_tomography", cfg, log)


# --------------------------------------------------------------- one summary per criterion
def plate_loss_table(issues, criterion):
    """Score of one criterion lost on each plate at each time: table with `time`, `pid`, `plate`, `loss`.
    An issue on a boundary is shared equally between its two plates."""
    g = issues[issues["criterion"] == criterion]
    if not len(g):
        return pd.DataFrame(columns=["time", "pid", "plate", "loss"])
    both = g["plate_b_id"].notna().values
    a = pd.DataFrame({"time": g["time"].values, "pid": g["plate_a_id"].values, "plate": g["plate_a"].values,
                      "loss": np.where(both, 0.5, 1.0) * g["loss"].values})
    b = pd.DataFrame({"time": g["time"].values[both], "pid": g["plate_b_id"].values[both],
                      "plate": g["plate_b"].values[both], "loss": 0.5 * g["loss"].values[both]})
    t = pd.concat([a[a["pid"].notna()], b])
    return t.groupby(["time", "pid"]).agg(loss=("loss", "sum"), plate=("plate", "first")).reset_index()


def criterion_summary(res, cfg, outdir, criterion, signed=None, rows=12, log=print):
    """Figure for one criterion: (a) its score through time with the moving-window mean and, for a
    criterion that rests on data, the number of observations; (b) the plates on which it loses most,
    against time. Panel b shows the score lost on each plate, or, for the two latitude criteria, how
    far the model has the plate too far north or south (`signed`: table with `time`, `pid`, `offset`)."""
    s = res["series"][res["series"]["criterion"] == criterion].sort_values("time")
    tab = plate_loss_table(res["issues"], criterion)
    if not len(s) or not s["score"].notna().any() or not len(tab):
        return None, []
    times = np.asarray(res["times"], dtype=float)
    q = res["quality"]
    top = tab.groupby("pid")["loss"].sum().sort_values(ascending=False).head(rows).index.tolist()
    names = tab.drop_duplicates("pid").set_index("pid")["plate"]
    step = float(np.median(np.diff(np.sort(times)))) if len(times) > 1 else 1.0
    grid = np.full((len(top), len(times)), np.nan)
    order = np.sort(times)
    col = {t: k for k, t in enumerate(order)}
    src = tab if signed is None else signed.rename(columns={"offset": "loss"})
    for r in src[src["pid"].isin(top)].itertuples():
        if r.time in col:
            grid[top.index(r.pid), col[r.time]] = r.loss
    w = cfg["figures"]["width_mm"] * MM
    h = 0.24 * w + 0.03 * w * len(top) + 0.09 * w
    fig, axes = plt.subplots(2, 1, figsize=(w, h), sharex=True,
                             gridspec_kw=dict(height_ratios=[0.24, 0.03 * len(top)], hspace=0.08, left=0.3,
                                              right=0.86, top=1 - 0.012 * w / h, bottom=0.075 * w / h))
    ax = axes[0]
    data = bool(res["criteria"].set_index("criterion")["data"].get(criterion, False))
    if data:
        ax2 = ax.twinx()
        ax2.bar(s["time"], s["n"], width=step, color="0.85", lw=0)
        ax2.set_ylabel("Data")
        ax2.set_ylim(0, max(1.0, float(s["n"].max())) * 1.6)
        ax.set_zorder(ax2.get_zorder() + 1)
        ax.patch.set_visible(False)
    ax.plot(s["time"], s["score"], color="0.6", lw=0.6)
    if f"s_{criterion}" in q:
        ax.plot(q["time"], q[f"s_{criterion}"], color=COLOURS.get(criterion, "k"), lw=1.3)
    ax.set_ylim(-0.03, 1.22)
    ax.set_yticks([0, 0.5, 1])
    ax.set_ylabel("Score")
    _letter(ax, 0, f"  {LABELS.get(criterion, criterion)}")
    ax = axes[1]
    ext = [order.min() - step / 2, order.max() + step / 2, len(top) - 0.5, -0.5]
    if signed is None:
        vmax = max(0.02, float(np.nanpercentile(grid, 98))) if np.isfinite(grid).any() else 0.1
        im = ax.imshow(grid, aspect="auto", extent=ext, cmap="YlOrBr", vmin=0, vmax=vmax, interpolation="nearest")
        label = "Score lost"
    else:
        im = ax.imshow(grid, aspect="auto", extent=ext, cmap="RdBu_r", vmin=-20, vmax=20, interpolation="nearest")
        label = "Too far S | N (deg)"
    ax.set_yticks(range(len(top)))
    ax.set_yticklabels([f"{str(names.get(p, ''))[:24]} ({int(p)})" for p in top])
    ax.tick_params(axis="y", length=0)
    pos = ax.get_position()
    tall = pos.height * h > 1.1                       # inches: room for a label along the bar
    cax = fig.add_axes([0.875, pos.y0, 0.014, pos.height])
    cb = fig.colorbar(im, cax=cax, format="%.2g")
    if not tall:
        cb.set_ticks(list(im.get_clim()))
    if tall:
        cb.set_label(label)
    else:
        cax.set_title(label, fontsize=cfg["figures"]["min_font_pt"], loc="left", pad=3)
    _time_axis(ax, times)
    lo = float(s.loc[s["score"].notna(), "time"].min())
    hi = float(s.loc[s["score"].notna(), "time"].max())
    ax.set_xlim(min(times.max(), hi + 2 * step), max(times.min(), lo - 2 * step))
    return _save(fig, outdir, f"criterion_{criterion}", cfg, log)


# ------------------------------------------------------------------------ worst maps
def worst_times(quality, n, min_sep):
    """Times of the n lowest quality factors, at least `min_sep` Myr apart."""
    q = quality.dropna(subset=["Q"]).sort_values("Q")
    picked = []
    for t in q["time"]:
        if all(abs(t - p) >= min_sep for p in picked):
            picked.append(float(t))
        if len(picked) == n:
            break
    return picked


def worst_maps(res, cfg, outdir, log=print):
    """Figure: reconstructions at the weakest times with the detected issues, continental crust and
    plate boundaries (Mollweide, point renderings)."""
    model, issues, q = res["model"], res["issues"], res["quality"]
    n = int(cfg["figures"]["worst_time_maps"])
    picks = worst_times(q, n, max(float(cfg["window_myr"]), 2 * float(cfg["time"]["step"])))
    if not picks:
        return None, []
    ncol = 2
    nrow = int(np.ceil(len(picks) / ncol))
    w = cfg["figures"]["width_mm"] * MM
    fig = plt.figure(figsize=(w, 0.262 * w * nrow + 0.085 * w))
    used = []
    btypes = [("SubductionZone", "#0072B2", "Subduction zone"), ("MidOceanRidge", "#D55E00", "Ridge"),
              (None, "0.45", "Other boundary")]
    for k, t in enumerate(picks):
        ax = fig.add_subplot(nrow, ncol, k + 1, projection="mollweide")
        snap = Snap(model, t, cfg)
        g = snap.grid
        cont = g[g["continental"]]
        ax.scatter(np.radians(cont["lon"]), np.radians(cont["lat"]), s=1.6, color="0.82", lw=0,
                   rasterized=True)
        b = snap.boundaries
        for ftype, colour, _ in btypes:
            sub = b[b["ftype"] == ftype] if ftype else b[~b["ftype"].isin(["SubductionZone", "MidOceanRidge"])]
            ax.scatter(np.radians(sub["lon"]), np.radians(sub["lat"]), s=0.5, color=colour, lw=0,
                       rasterized=True)
        it = issues[(issues["time"] == t) & (issues["qloss"] > 0)].sort_values("qloss")
        if len(it):
            size = 6 + 260 * np.sqrt(it["qloss"].values / max(it["qloss"].max(), 1e-9)) * np.sqrt(
                min(1.0, it["qloss"].max() / 0.05))
            for c in it["criterion"].unique():
                mk = (it["criterion"] == c).values
                ax.scatter(np.radians(it["lon"].values[mk]), np.radians(it["lat"].values[mk]),
                           s=size[mk], facecolor=COLOURS.get(c, "k"), edgecolor="k", lw=0.25,
                           alpha=0.85, zorder=5)
                if c not in used:
                    used.append(c)
        ax.set_xticklabels([])
        ax.set_yticklabels([])
        ax.grid(True, lw=0.2, color="0.8")
        Q = float(q.loc[q["time"] == t, "Q"].iloc[0])
        ax.text(0.0, 1.0, f"{string.ascii_lowercase[k]}", transform=ax.transAxes, fontweight="bold",
                va="top", ha="left")
        ax.text(1.0, 1.0, f"{t:g} Ma, Q = {Q:.2f}", transform=ax.transAxes, va="top", ha="right")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.985, bottom=0.085 / (0.262 * nrow + 0.085) + 0.01,
                        wspace=0.03, hspace=0.06)
    handles = [plt.Line2D([], [], marker="o", ls="", ms=4.5, mfc=COLOURS.get(c, "k"), mec="k", mew=0.3,
                          label=LABELS.get(c, c)) for c in used]
    handles += [plt.Line2D([], [], color=colour, lw=1.2, label=label) for _, colour, label in btypes]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, columnspacing=1.2,
               handlelength=1.3)
    return _save(fig, outdir, "worst_times_maps", cfg, log)


def make_all(res, cfg, outdir, log=print):
    """Draw every figure of a run; returns ({name: path}, {name: lettering problems}). A figure that
    fails is reported and skipped."""
    style(cfg)
    Path(outdir).mkdir(parents=True, exist_ok=True)
    out, checks = {}, {}
    for name, func in (("quality_timeline", quality_timeline), ("criteria_scores", criteria_panels),
                       ("paleolatitude", paleolatitude), ("paleomag_frame", paleomag_frame),
                       ("climate_lithology", climate_lithology), ("hotspot_tracks", hotspot_tracks),
                       ("kinematic_diagnostics", kinematic_summary), ("slab_tomography", slab_tomography),
                       ("worst_times_maps", worst_maps)):
        try:
            path, problems = func(res, cfg, outdir, log)
            if path is not None:
                out[name], checks[name] = path, problems
        except Exception as exc:                                  # a figure must not lose a run
            log(f"  WARNING figure {name} failed: {type(exc).__name__}: {exc}")
    try:
        from .video import signed_latitude_offsets
        signed = signed_latitude_offsets(res, cfg)
    except Exception:
        signed = {}
    for criterion in res["criteria"]["criterion"]:
        try:
            path, problems = criterion_summary(res, cfg, outdir, criterion, signed.get(criterion), log=log)
            if path is not None:
                out[f"criterion_{criterion}"], checks[f"criterion_{criterion}"] = path, problems
        except Exception as exc:
            log(f"  WARNING figure criterion_{criterion} failed: {type(exc).__name__}: {exc}")
    write_checks(outdir)
    return out, checks
