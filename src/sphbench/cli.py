import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from .adapters import adapters
from .assets.registry import Registry
from .cases import catalog, description
from .io import Paths, identifier, read_json, save_json
from .ir import build, validate
from .runner import execute, suite


def parser():
    cli = argparse.ArgumentParser(prog="bench", description="SI particle / deformable contact benchmark platform")
    cli.add_argument("--root", type=Path, help="benchmark project, case catalog and local_paths.json")
    sub = cli.add_subparsers(dest="command", required=True)
    a = sub.add_parser("assets")
    a.add_argument("action", choices=("list", "fetch", "prepare", "verify"))
    a.add_argument("asset", nargs="?")
    a.add_argument("--variant", default="base")
    c = sub.add_parser("case")
    c.add_argument("action", choices=("list", "inspect", "build", "verify"))
    c.add_argument("case", nargs="?")
    c.add_argument("--arm")
    c.add_argument("--resolution", default="base")
    c.add_argument("--out", type=Path)
    s = sub.add_parser("solvers")
    s.add_argument("action", choices=("list", "check"))
    s.add_argument("solver", nargs="?")
    r = sub.add_parser("run")
    r.add_argument("case", help="registered case ID or an existing bundle directory")
    r.add_argument("--arm")
    r.add_argument("--resolution", default="base")
    r.add_argument("--solver", default="sphipc_cuda")
    r.add_argument("--no-preview", action="store_true")
    matrix = sub.add_parser("suite")
    matrix.add_argument("action", choices=("run", "verify"))
    matrix.add_argument("definition", help="suite JSON path or registered suite ID")
    matrix.add_argument("--solvers", nargs="+")
    matrix.add_argument("--arms", nargs="+", help="registered subset including the baseline arm")
    matrix.add_argument("--resolution", choices=("base", "standard", "fine"))
    for p in (c, r, matrix):
        p.add_argument("--window-s", type=float, help="run the registered physical prefix ending at this outer boundary")
    for p in (r, matrix):
        p.add_argument("--runs-root", type=Path)
        p.add_argument("--export-review", action="store_true")
        p.add_argument("--with-tets", action="store_true")
        p.add_argument("--timeout-s", type=float, help="wall-clock solve budget for each arm/solver")
    for name in ("measure", "audit", "preview", "export-review", "compare"):
        post = sub.add_parser(name)
        post.add_argument("directory", type=Path)
        if name in ("preview", "compare"):
            post.add_argument("--out", type=Path, help="destination directory for the figures and MP4")
        if name == "compare":
            post.add_argument("--runs", type=Path, nargs="+", help="completed runs matching an independently verified suite")
            post.add_argument("--all-keyframe-views", action="store_true",
                              help="include every configured comparison view on the keyframe sheet")
            post.add_argument("--fixed-bounds", action="store_true",
                              help="keep the first arm's configured camera bounds even when liquid leaves the view")
            post.add_argument("--detail-time-s", type=float,
                              help="add a close-up of the tetrahedral solids at this shared outer time")
        if name == "export-review":
            post.add_argument("--stride", type=int, default=1)
            post.add_argument("--with-tets", action="store_true")
    return cli


def dispatch(args, paths):
    action = getattr(args, "action", None)
    if args.command == "assets":
        registry = Registry(paths)
        if action == "list":
            return {k: list(v["variants"]) for k, v in registry.entries.items()}
        if action == "fetch":
            return registry.fetch(args.asset)
        return getattr(registry, action)(args.asset, args.variant)
    if args.command == "case":
        if action == "list":
            return sorted(catalog(paths))
        if action == "verify":
            return validate(Path(args.case))["hashes"]
        spec = description(paths, args.case, args.resolution)
        if action == "inspect":
            return spec
        arm = args.arm or spec["baseline_arm"]
        out = (args.out or paths.root / "exported_cases" / args.case / arm / args.resolution).resolve()
        out.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=out.parent) as temp:
            bundle = build(paths, args.case, arm, args.resolution, Path(temp) / "bundle", args.window_s)
            native = adapters(paths)["sphipc_cpu"]
            if native.exe.is_file():
                save_json(bundle / "preflight.json", native.prepare_input(bundle, Path(temp) / "native"))
            else:
                save_json(bundle / "preflight.json", dict(passed=None, reason="CPU executable unavailable"))
            if out.exists():
                raise FileExistsError(f"Bundle already exists: {out}")
            bundle.rename(out)
        return out
    if args.command == "solvers":
        installed = adapters(paths)
        chosen = [args.solver] if args.solver else list(installed)
        result = {name: installed[name].capabilities() for name in chosen}
        if action == "check":
            for name in chosen:
                try:
                    result[name]["installation"] = installed[name].check_available()
                except (RuntimeError, ValueError, OSError, subprocess.SubprocessError) as exc:
                    result[name]["unavailable"] = str(exc)
            if any("unavailable" in s for s in result.values()):
                raise ValueError(json.dumps(result, ensure_ascii=False, indent=2))
        return result
    if args.command in ("run", "suite"):
        root = (args.runs_root or paths.runs).resolve()
        root.mkdir(parents=True, exist_ok=True)
        options = dict(review=args.export_review, with_tets=args.with_tets, timeout_s=args.timeout_s)
        if args.command == "suite":
            spec = Path(args.definition)
            if not spec.is_file():
                spec = paths.root / "suites" / (identifier(args.definition) + ".json")
            definition = read_json(spec)
            if args.arms:
                if (len(set(args.arms)) != len(args.arms) or definition["baseline_arm"] not in args.arms
                        or not set(args.arms) <= set(definition["arms"])):
                    raise ValueError("Choose distinct registered arms including the baseline")
                definition["arms"] = args.arms
                for key in ("varied_fields", "expected_invariants"):
                    if isinstance(definition.get(key), dict):
                        definition[key] = {k:v for k,v in definition[key].items() if k in args.arms}
            if args.resolution:
                definition["resolution"] = args.resolution
            return suite(paths, definition, root, solvers=args.solvers, verify_only=action == "verify", window_s=args.window_s, **options)
        with tempfile.TemporaryDirectory(dir=root) as temp:
            bundle = Path(args.case)
            if bundle.is_dir():
                if args.arm or args.resolution != "base" or args.window_s is not None:
                    raise ValueError("An existing bundle already defines its arm, resolution and clock")
            else:
                bundle = build(paths, args.case, args.arm, args.resolution, Path(temp) / "bundle", args.window_s)
            return execute(paths, bundle.resolve(), args.solver, root / "single", preview=not args.no_preview, **options)
    run = args.directory.resolve()
    if args.command == "audit":
        adapter = adapters(paths)[read_json(run / "run_meta.json")["solver"]]
        report = adapter.run_audit(run / "case_bundle", run / "native_raw", run)
        save_json(run / "audit.json", report)
        if report["passed"] is False:
            raise ValueError(f"Failed independent audit: {run / 'audit.json'}")
        return report
    if args.command == "measure":
        from .metrics import measure
        return measure(run)
    if args.command == "preview":
        from .visuals import render
        source = run
        if not (run/"standard_trajectory").is_dir():
            meta = read_json(run/"run_meta.json")
            adapter = adapters(paths)[meta["solver"]]
            if meta["status"] == "partial" and hasattr(adapter, "prepare_prefix_review"):
                source = adapter.prepare_prefix_review(run)
        return render([source], args.out.resolve() if args.out else run / "preview")
    if args.command == "export-review":
        from .review import export_review
        return export_review(run, args.stride, args.with_tets)
    from .visuals import compare
    return compare(run, runs=[r.resolve() for r in args.runs] if args.runs else None,
                   output=args.out.resolve() if args.out else None, dual_view_keyframes=args.all_keyframe_views,
                   detail_time_s=args.detail_time_s, fixed_bounds=args.fixed_bounds)


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        value = dispatch(args, Paths(args.root))
    except (KeyError, ValueError, OSError, RuntimeError, ImportError) as exc:
        print(f"bench: {exc}", file=sys.stderr)
        return 1
    print(value if isinstance(value, Path) else json.dumps(value, indent=2, ensure_ascii=False))
    return 0
