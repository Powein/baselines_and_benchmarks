"""Audit Jeske's native emitter lifetimes and compare the extended SI windows."""
import argparse
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure

from measure_jeske_alignment import diagnostics, nozzle_interiors, nozzle_meshes, port_ledger, write_table
from sphbench.io import csv_rows, fingerprint, read_json, save_json, sha256
from sphbench.ir import validate
from sphbench.trajectory import Trajectory


def endpoint_ledger(run, case, tr):
    """Independent per-serial AABB balance, including slot reuse across inlets."""
    work = run/"native_raw"
    box = case["outflows"][0]
    unit = read_json(work/"driver.json")["length_m"]
    mass = read_json(work/"effective.json")["particle_mass_kg"]
    expected = read_json(work/"native_counts.json")["observed_births"]
    if not (tr.data["mass"][:tr.nf] == mass).all():
        raise ValueError("IR particle masses disagree with the native rest mass")
    previous = np.zeros(expected, bool)
    seen = np.zeros_like(previous)
    returned = np.zeros_like(previous)
    tubes = nozzle_meshes(tr, case)
    entered = reentries = exited = interior = peak = 0
    first_return = None
    deepest = 0.
    for i, path in zip(tr.outer, sorted((work/"frames").glob("frame_*.npz")), strict=True):
        frame = tr.frame(i)
        with np.load(path) as raw:
            xyz, serial = raw["x"]*unit, raw["serial"]
            inside = np.all((xyz >= box["min"]) & (xyz <= box["max"]), axis=1)
            current = np.zeros_like(previous)
            current[serial[inside]] = True
        active = int(current.sum())
        # Native particles outside the box remain simulated until slot reuse.
        # A return of the same lifetime is an IR activation but not a disk birth.
        arrivals = current & ~previous
        if (active != inside.sum() or active != frame.active_fluid.sum()
                or arrivals.sum() != frame.born_fluid.sum()):
            raise ValueError(f"Native lifetimes disagree with IR in {path}")
        if (arrivals & seen).any():
            returned |= arrivals & seen
            reentries += int((arrivals & seen).sum())
            if first_return is None:
                first_return = frame.t_s
        entered += int((arrivals & ~seen).sum())
        exited += int((previous & ~current).sum())
        seen |= current
        previous = current
        if entered+reentries-exited != active:
            raise ValueError(f"Unbalanced endpoint {path}")
        hits, depth = nozzle_interiors(xyz[inside], tubes, 1e-6*tr.info["dx_m"])
        interior += hits
        deepest = max(deepest, depth)
        peak = max(peak, active)
    if entered != expected:
        raise ValueError("Missed an emission lifetime")
    return dict(endpoints=len(tr.outer), particle_mass_kg=mass, births=entered, exited=exited, peak=peak,
                reentries=reentries, returning_serials=int(returned.sum()), first_reentry_s=first_return,
                final=active, mass_error_kg=(entered+reentries-exited-active)*mass, nozzle_interior_samples=interior,
                max_depth_in_wall_m=deepest)


def inspect(run):
    case = validate(run/"case_bundle")
    meta, summary = (read_json(run/name) for name in ("run_meta.json", "summary.json"))
    solver = meta["solver"]
    if (solver not in ("jeske23", "sphipc_cuda") or summary["solver"] != solver
            or summary["status"] != "completed" or meta["status"] != "completed"
            or fingerprint(case) != meta["case_sha256"]):
        raise ValueError(f"Expected a completed and verified run in {run}")
    tr = Trajectory(run/"standard_trajectory")
    ledger = endpoint_ledger(run, case, tr) if solver == "jeske23" else read_json(run/"audit.json")["stages"][0]
    if solver == "sphipc_cuda" and (not summary["geometry_audit_passed"] or not summary["mass_budget_passed"]
                                    or ledger["spawn_clearance_failures"] or ledger["max_particle_change_kg"]):
        raise ValueError(f"Incomplete native certificate in {run}")
    _, ports = port_ledger(run, case, tr, solver, {})
    if sum(port["actual"] for port in ports) != ledger.get("births", ledger.get("spawned_particles")):
        raise ValueError("Emitter totals disagree with the domain ledger")
    chain = "chain_sections" in case["probes"]
    keys = (["chain_leaves", "orthogonal_depth_m", "sheet_width_m"] if chain else
            ["annulus_radius_m", "bell_throat_radius_m", "bell_axis_fill_y_m", "bell_bottom_clearance_m"])
    event = "orthogonal_x_leaf" if chain else "bell_axis_filled"
    series = []
    outer = (row for row in csv_rows(run/"metrics.csv") if row["outer"] == "1")
    for i, row in zip(tr.outer, outer, strict=True):
        if int(row["frame"]) != i or abs(float(row["t_s"])-tr.t[i]) > 1.e-12:
            raise ValueError("Endpoint clock mismatch")
        series.append(dict(case=summary["case"], resolution=summary["resolution"], solver=solver, t_s=tr.t[i],
                           detected=int(row[event]), **{k: float(row[k]) if row[k] else None for k in keys}))
    tail = [r for r in series if r["t_s"] >= .8*tr.t[-1]-1.e-12]
    spans = []
    for row in series:
        if row["detected"]:
            if not spans or row["t_s"]-spans[-1][1] > 1.5*case["stages"][0]["dt_s"]:
                spans.append([row["t_s"], row["t_s"]])
            spans[-1][1] = row["t_s"]
    result = dict(case=summary["case"], resolution=summary["resolution"], arm=summary["arm"], solver=solver,
                  run_id=run.name, dx_m=tr.info["dx_m"], wall_s=summary["wall_time_s"],
                  peak_ram_mib=summary["peak_ram_mib"], sha256=meta["case_sha256"],
                  executable_sha256=meta["solver_version"]["executable_sha256"],
                  worker_sha256=meta["solver_version"].get("worker_sha256"), metrics_sha256=sha256(run/"metrics.csv"),
                  tail_frames=len(tail), tail_detections=sum(r["detected"] for r in tail), spans_s=spans,
                  native=diagnostics(run, case, meta, summary), ports=ports)
    if solver == "jeske23":
        result["endpoint_ledger"] = ledger
    else:
        result["peak_vram_mib"] = summary["peak_vram_mib"]
        result["rejections"] = list(csv_rows(run/"native_raw"/"advance"/"rejections.csv"))
    return result, series


def plot(series, target):
    fig = Figure(figsize=(9, 6), layout="constrained")
    top, middle, lower = fig.subplots(3, 1, sharex=False)
    middle.sharex(top)
    for rows in series:
        t = np.array([r["t_s"]*1000 for r in rows])
        if "chain_leaves" in rows[0]:
            label = rows[0]["resolution"]
            line, = top.step(t, [r["chain_leaves"] for r in rows], label=label, where="post")
            middle.plot(t, [(r["orthogonal_depth_m"] or np.nan)*1000 for r in rows],
                        color=line.get_color(), lw=1.5)
        else:
            for key, label in (("annulus_radius_m", "widest ring"), ("bell_throat_radius_m", "throat")):
                lower.plot(t, [(r[key] or np.nan)*1000 for r in rows], label=label)
            lower.fill_between(t, 0, 1, where=[bool(r["detected"]) for r in rows],
                               transform=lower.get_xaxis_transform(), color="#13775c", alpha=.14, label="filled core")
    top.set(ylabel="Alternating leaves", title="Jeske23   /   Fluid chain", yticks=range(5))
    middle.set(ylabel="Second leaf\ndepth (mm)", xlabel="Time (ms)")
    lower.set(ylabel="Radius (mm)", xlabel="Time (ms)", title="Jeske23   /   Opposed jets")
    for ax, previous in ((top, 135), (middle, 135), (lower, 240)):
        ax.set_xlim(left=0)
        ax.axvline(previous, ls="--", color=".42", lw=1, label="prior endpoint")
        ax.grid(alpha=.2)
    top.legend(loc="upper left", ncols=4, frameon=False, fontsize=9)
    lower.legend(loc="lower left", ncols=4, frameon=False, fontsize=9)
    fig.savefig(target, dpi=160)


def particle_views(runs, records, target):
    """Show actual outer endpoints, without a reconstructed surface."""
    chains = [(r, info) for r, info in zip(runs, records) if info["case"] == "jeske_fluid_chain"]
    bell = next(r for r, info in zip(runs, records) if info["case"] == "jeske_water_bell")
    fig = Figure(figsize=(2.8*len(chains)+4, 7.5), layout="constrained")
    axes = fig.subplots(2, len(chains)+1, width_ratios=[1]*len(chains)+[1.45])

    def draw(ax, tr, t, horizontal, vertical, bounds, section=False):
        i = int(np.argmin(abs(tr.t-t)))
        if abs(tr.t[i]-t) > 1.e-12:
            raise ValueError(f"Missing outer endpoint {t}")
        frame = tr.frame(i)
        points = frame.x[:tr.nf][frame.active_fluid]*1000
        dx = 1000*tr.info["dx_m"]
        if section:
            points = points[abs(points[:, 1]+115) <= dx]
        axis = "XYZ".index(horizontal)
        ax.scatter(points[:, axis], points[:, "XYZ".index(vertical)], s=(2.25*dx)**2,
                   alpha=.72 if section else .38, color="#08688c", edgecolors="none")
        ax.set(xlim=bounds[:2], ylim=bounds[2:], xlabel=horizontal+" (mm)", ylabel=vertical+" (mm)")
        ax.tick_params(labelsize=8)
        ax.set_aspect("equal")
        ax.grid(alpha=.15)

    for col, (run, info) in enumerate(chains):
        tr = Trajectory(run/"standard_trajectory")
        for row, axis in enumerate(("Z", "X")):
            ax = axes[row, col]
            draw(ax, tr, .108, axis, "Y", (-16, 16, -110, 5))
            ax.set_title(info["resolution"]+"   /   "+axis+"Y", fontsize=10)
    tr = Trajectory(bell/"standard_trajectory")
    for row, t in enumerate((.240, .336)):
        ax = axes[row, -1]
        draw(ax, tr, t, "X", "Z", (-19, 19, -19, 19), section=True)
        ax.set_title(f"Bell   /   {1000*t:.0f} ms", fontsize=10)
    fig.suptitle("Jeske23    |    Chain projections at 108 ms     •     Bell sections at Y = −115 mm", fontsize=12)
    fig.savefig(target, dpi=160)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path, nargs="+")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    records, series = zip(*(inspect(r) for r in args.runs))
    write_table(args.out/"endpoints.csv", [row for trace in series for row in trace])
    external = [i for i, r in enumerate(records) if r["solver"] == "jeske23"]
    plot([series[i] for i in external], args.out/"windows.png")
    particle_views([args.runs[i] for i in external], [records[i] for i in external], args.out/"particles.png")
    files = ["endpoints.csv", "windows.png", "particles.png"]
    if len(external) < len(records):
        from extension_sections import pair_sections
        files += pair_sections(args.runs, records, args.out)
    hashes = {f: sha256(args.out/f) for f in files}
    save_json(args.out/"index.json", dict(runs=records, sha256=hashes))


if __name__ == "__main__":
    main()
