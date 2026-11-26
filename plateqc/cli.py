"""Command line: python -m plateqc {check,run} <model config> [options]; python -m plateqc report
<results folder>; python -m plateqc compare <results folder> <results folder> [...]; python -m plateqc
reweight <results folder> --rank <criterion>=<rank> --weight <criterion>=<weight>.

The weights of the criteria are a choice of the user. They follow from the ranks in config/default.yaml
unless a model file or the command line (--rank, --weight) sets other ranks or weights; `reweight` and
`compare` apply another weighting to finished runs without evaluating anything again."""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

from .config import load_config, resolve_path, times_from_config


def _overrides(a):
    """Configuration overrides given on the command line: time range, step, window and output folder."""
    o = {"time": {}}
    for key, attr in (("min", "tmin"), ("max", "tmax"), ("step", "step")):
        if getattr(a, attr, None) is not None:
            o["time"][key] = getattr(a, attr)
    if getattr(a, "window", None) is not None:
        o["window_myr"] = a.window
    if getattr(a, "out", None):
        o["output"] = {"root": str(Path(a.out).expanduser().resolve())}
    weighting = _weighting(a)
    if weighting:
        o["criteria"] = weighting
    return o


def _weighting(a):
    """Ranks and weights given with --rank and --weight (scoring.parse_weighting)."""
    from .scoring import parse_weighting
    return parse_weighting(getattr(a, "rank", None), getattr(a, "weight", None))


def _check_weighting(cfg, weighting):
    """Every criterion named with --rank or --weight exists in the configuration."""
    unknown = sorted(set(weighting) - set(cfg["criteria"]))
    if unknown:
        raise SystemExit(f"unknown criterion in --rank/--weight: {', '.join(unknown)}; known: "
                         f"{', '.join(cfg['criteria'])}")


def check(a):
    """Verify that everything a run needs is in place, without running it."""
    cfg = load_config(a.config, _overrides(a))
    _check_weighting(cfg, _weighting(a))
    ok = True
    print(f"model config : {cfg['_model_config_path']}")
    print(f"project root : {cfg['_project_root']}")
    for mod in ("pygplates", "gplately", "numpy", "pandas", "scipy", "matplotlib", "yaml"):
        try:
            m = __import__(mod)
            print(f"  {mod:12s} {getattr(m, '__version__', '')}")
        except Exception as exc:
            ok = False
            print(f"  {mod:12s} MISSING ({exc})")
    from . import datasets
    for name in datasets.needed_datasets(cfg):
        p = datasets.dataset_path(cfg, name) if name in cfg["datasets"] else None
        good = p is not None and Path(p).exists()
        ok &= good
        print(f"  dataset {name:20s} {'ok     ' if good else 'MISSING'} {p}")
    for what, p in datasets.auxiliary_inputs(cfg):
        good = Path(p).exists()
        ok &= good
        print(f"  {what:28s} {'ok     ' if good else 'MISSING'} {p}")
    m = cfg["model"]
    if m.get("source", "files") == "files":
        for key in ("rotation_files", "topology_files", "static_polygons", "continental_polygons"):
            for p in m.get(key) or []:
                good = resolve_path(cfg, p).exists()
                ok &= good
                print(f"  model {key:22s} {'ok     ' if good else 'MISSING'} {resolve_path(cfg, p)}")
    if m.get("source", "files") == "pmm":
        from .model import pmm_server_status
        reachable, lines = pmm_server_status()
        print(f"  plate-model server     {'reachable' if reachable else 'NOT USABLE: models load from the local cache'}")
        for line in lines:
            print(f"    {line}")
    if ok:
        from .model import PlateModel
        t0 = time.time()
        model = PlateModel(cfg)
        times = times_from_config(cfg)
        print(f"model '{model.name}' loads in {time.time() - t0:.0f} s; frame {model.frame_text()}; "
              f"{len(times)} times {times.min():g}-{times.max():g} Ma")
    print("READY" if ok else "NOT READY: fix the entries marked MISSING")
    return 0 if ok else 1


def run(a):
    """Evaluate the model and write its results folder."""
    from . import engine, report
    cfg = load_config(a.config, _overrides(a))
    _check_weighting(cfg, _weighting(a))
    if a.continents_only:
        # the model as a model of continental motion: comparable with rotation-only models
        cfg["model"]["topologies"] = False
        cfg["model"]["name"] = cfg["model"]["name"] + "_continents"
        cfg["criteria"].setdefault("seafloor_spreading", {})["enabled"] = False
    t = cfg["time"]
    tag = a.tag or f"{t['min']:g}-{t['max']:g}Ma_step{t['step']:g}"
    lines = []

    def log(msg):
        """Print a line and keep it for run.log."""
        print(msg, flush=True)
        lines.append(msg)

    res = engine.run(cfg, nproc=a.nproc, log=log)
    final = report.write_all(res, cfg, tag, log)
    (final / "run.log").write_text("\n".join(lines) + "\n")
    print(f"report: {final / 'report.html'}")
    return 0


def report(a):
    """Redraw the figures and rewrite the report of a finished run (no recomputation)."""
    from . import report as rep
    rep.rerender(a.folder)
    return 0


def video(a):
    """Write one video per criterion for a finished run: global maps through time (needs PyGMT and ffmpeg)."""
    from . import video as vid
    vid.make_videos(a.folder, criteria=a.criteria.split(",") if a.criteria else None, step=a.step, fps=a.fps,
                    nproc=a.nproc)
    return 0


def compare(a):
    """Set finished runs side by side on the criteria and times they have in common."""
    from . import compare as cmp
    cmp.compare(a.folders, out=a.out, weighting=_weighting(a))
    return 0


def reweight(a):
    """The quality factor of a finished run under another weighting of its criteria (nothing is evaluated again)."""
    from . import compare as cmp
    cmp.reweight(a.folder, weighting=_weighting(a), out=a.out)
    return 0


def _weighting_options(p):
    """--rank and --weight, each repeatable."""
    p.add_argument("--rank", action="append", metavar="CRITERION=RANK",
                   help="rank of a criterion (1 matters most); repeat for several criteria")
    p.add_argument("--weight", action="append", metavar="CRITERION=WEIGHT",
                   help="weight of a criterion, replacing the one that follows from its rank (0 leaves it out "
                        "of the quality factor); repeat for several criteria")


def main(argv=None):
    """Entry point of `python -m plateqc`: parse the command line and dispatch to check, run or report."""
    ap = argparse.ArgumentParser(prog="plateqc", description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name, func in (("check", check), ("run", run)):
        p = sub.add_parser(name, help=func.__doc__)
        p.add_argument("config", help="model configuration (YAML), e.g. config/models/Cao2024.yaml")
        p.add_argument("--tmin", type=float, help="youngest time (Ma)")
        p.add_argument("--tmax", type=float, help="oldest time (Ma)")
        p.add_argument("--step", type=float, help="time step (Myr)")
        p.add_argument("--window", type=float, help="moving-window width (Myr)")
        if name == "run":
            p.add_argument("--nproc", type=int, default=1, help="worker processes")
            p.add_argument("--tag", help="name of the results folder (default: time range and step)")
            p.add_argument("--out", help="folder that receives <model>/<tag>/ (default: results/)")
            p.add_argument("--continents-only", action="store_true",
                           help="evaluate without plate boundaries, on the criteria that need none; the "
                                "results go to <model>_continents/")
        _weighting_options(p)
        p.set_defaults(func=func)
    p = sub.add_parser("report", help=report.__doc__)
    p.add_argument("folder", help="results folder of a finished run, e.g. results/Cao2024/<tag>")
    p.set_defaults(func=report)
    p = sub.add_parser("video", help=video.__doc__)
    p.add_argument("folder", help="results folder of a finished run")
    p.add_argument("--criteria", help="comma-separated criteria (default: all that reported an issue)")
    p.add_argument("--step", type=float, help="spacing of the frames in Myr (default: the step of the run)")
    p.add_argument("--fps", type=int, default=8, help="frames per second")
    p.add_argument("--nproc", type=int, default=1, help="worker processes")
    p.set_defaults(func=video)
    p = sub.add_parser("compare", help=compare.__doc__)
    p.add_argument("folders", nargs="+", help="results folders of two or more finished runs")
    p.add_argument("--out", help="folder for the comparison (default: results/compare/<runs>)")
    _weighting_options(p)
    p.set_defaults(func=compare)
    p = sub.add_parser("reweight", help=reweight.__doc__)
    p.add_argument("folder", help="results folder of a finished run, e.g. results/Cao2024/<tag>")
    p.add_argument("--out", help="folder for the result (default: <run folder>_reweighted)")
    _weighting_options(p)
    p.set_defaults(func=reweight)
    a = ap.parse_args(argv)
    try:
        return a.func(a)
    except ValueError as exc:            # a malformed or unknown --rank/--weight, or a run that cannot be read
        print(f"plateqc: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
