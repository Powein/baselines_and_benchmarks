"""Replay sponge self-contact, duck/tray contact and solid support of the duck."""
import argparse
import csv
from pathlib import Path
import shutil
import tempfile

import numpy as np

from sphbench.adapters.native import Native
from sphbench.io import Paths, csv_rows, read_json
from sphbench.probes_group4 import outer_sample_ids
from sphbench.trajectory import Trajectory


def support_windows(run, tr, case, rows, name=None, prefix="duck"):
    """Integrate the actual fluid load over sliding 20 ms windows on the contact clock."""
    if name is None:
        name = case["probes"]["duck_motion"]["duck"]
    duck = next(group for group in case["groups"] if group["name"] == name)
    mass = tr.data["mass"][duck["start"]:duck["start"]+duck["count"]].sum()
    weight = mass * abs(case["physics"]["gravity"])
    force = tr.data["wall_force_N"][1:,duck["id"],1]
    field = prefix+"_any_solid_active_stencils"
    measured = [row for row in rows if row.get(field) not in (None, "")]
    if not measured:
        raise ValueError("No native duck contact measurements are available")
    contact_t = np.asarray([float(row["t_s"]) for row in measured])
    contact = np.asarray([int(row[field]) for row in measured])
    metrics = list(csv_rows(run/"metrics.csv"))
    lift = np.array([float(row[prefix+"_com_lift_m"]) for row in metrics])
    gap = np.array([float(row[prefix+"_bottom_gap_m"]) for row in metrics])
    tilt = np.array([float(row[prefix+"_tilt_deg"]) for row in metrics])
    with (run/(prefix+"_support_windows.csv")).open("w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out)
        writer.writerow(["start_s", "end_s", "fluid_force_y_over_weight", "min_lift_m", "max_lift_m",
                         "min_floor_gap_m", "min_tilt_deg", "max_tilt_deg", "max_duck_solid_stencils", "contact_samples"])
        for end in contact_t[contact_t >= contact_t[0]+.020-1e-12]:
            start = max(0., end-.020)
            duration = np.minimum(end, tr.t[1:]) - np.maximum(start, tr.t[:-1])
            valid = duration > 1e-14
            ratio = np.average(force[valid], weights=duration[valid]) / weight
            accepted = (tr.t >= start-1e-12) & (tr.t <= end+1e-12)
            queried = (contact_t >= start-1e-12) & (contact_t <= end+1e-12)
            writer.writerow([start, end, ratio, lift[accepted].min(), lift[accepted].max(), gap[accepted].min(),
                             tilt[accepted].min(), tilt[accepted].max(), contact[queried].max(), queried.sum()])


def sample_contacts(run, stride, duck_window_ms=None, interval_ms=None):
    tr = Trajectory(run / "standard_trajectory")
    case = read_json(run / "case_bundle/case.json")
    adapter = Native(Paths(), "cuda")
    if adapter.check_available()["executable_sha256"] != read_json(run/"run_meta.json")["solver_version"]["executable_sha256"]:
        raise ValueError("Replay needs the executable used for this trajectory")
    health = read_json(run / "native_raw/preflight.json")["native"]
    distance = float(health["solid_dhat_m"])
    ids = {g["name"]: g["id"] for g in case["groups"]}
    tri = tr.data["tri"]
    owner = tr.data["body_id"][tri[:, 0]]
    skins = {}
    if "sponge_squeeze" in case["probes"]:
        skins["sponge_only_active_stencils"] = owner == ids[case["probes"]["sponge_squeeze"]["sponge"]]
    ducks = {name: name for name in case["probes"].get("wet_ducks", {}).get("ducks", [])}
    if "duck_motion" in case["probes"]:
        duck = case["probes"]["duck_motion"]["duck"]
        ducks[duck] = "duck"
        skins["duck_and_tray_active_stencils"] = np.isin(owner, [ids[duck], ids["tray"]])
    if ducks:
        skins["all_solids"] = np.ones(len(owner), dtype=bool)
        skins.update({"without_"+prefix: owner != ids[name] for name, prefix in ducks.items()})
    source = run / "native_raw" / case["stages"][0]["name"]
    if duck_window_ms is None:
        outer = outer_sample_ids(tr, stride, None if interval_ms is None else interval_ms/1000)
        frames = [(j, tr.outer[j]) for j in outer]
        target = run / "sponge_self_contact.csv"
    else:
        begin, end = duck_window_ms
        if not ducks or not 0 <= begin < end <= 1000*tr.t[-1]+1e-9:
            raise ValueError("The requested duck window must be inside the trajectory")
        outer_ids = {i: j for j, i in enumerate(tr.outer)}
        accepted = np.flatnonzero((tr.t >= begin/1000-1e-12) & (tr.t <= end/1000+1e-12))
        if not len(accepted):
            raise ValueError("The requested window contains no accepted configurations")
        frames = [(outer_ids.get(i), i) for i in accepted]
        skins = {key: mask for key, mask in skins.items() if key == "all_solids" or key.startswith("without_")}
        target = run / f"duck_solid_contact_{begin:g}_{end:g}ms.csv"
    rows = [dict(outer_frame=j, accepted_frame=i, t_s=tr.t[i], solid_dhat_m=distance) for j, i in frames]
    with tempfile.TemporaryDirectory() as tmp:
        job = Path(tmp)
        src = job / "input"
        shutil.copytree(source / "input", src)
        dims = (source / "adapter.txt").read_text().split()
        config = (source / "physics.ini").read_text().splitlines()
        (job / "physics.ini").write_text("\n".join(f"dhat={distance:.17g}" if v.startswith("dhat=") else v
                                                   for v in config) + "\n", encoding="ascii")
        # Keep the original masses, FEM cells, reference areas and barrier scale.
        # Zero stencils in the duck/tray query rules out solid support from the tray.
        for field, skin in skins.items():
            tri[skin].astype("<i8").tofile(src / "surface.bin")
            tr.data["surface_material"][skin].astype("<i8").tofile(src / "surface_material.bin")
            dims[3] = str(skin.sum())
            (job / "adapter.txt").write_text(" ".join(dims), encoding="ascii")
            for row in rows:
                i = row["accepted_frame"]
                tr.data["x"][i].astype("<f8").tofile(src / "x_initial.bin")
                adapter.command(job, "health", ["--contact-health", src, job])
                result, = csv_rows(job / "health.log")
                if not np.isclose(float(result["solid_dhat_m"]), distance, rtol=1e-12, atol=0.):
                    raise ValueError("Isolated contact query changed the activation distance")
                row[field] = int(result["active"])
                if field == "sponge_only_active_stencils":
                    row["barrier_energy_J"] = float(result["energy_J"])
    if ducks:
        for row in rows:
            # Disjoint material bodies share no triangles or FEM nodes. At the same
            # configuration and activation distance, this difference isolates every
            # solid stencil involving the duck, including a possible rack or sponge contact.
            all_active = row.pop("all_solids")
            for prefix in ducks.values():
                others = row.pop("without_"+prefix)
                if all_active < others:
                    raise ValueError("Removing the duck increased the active stencil count")
                row[prefix+"_any_solid_active_stencils"] = all_active - others
    with target.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    if duck_window_ms is None or "wet_ducks" in case["probes"]:
        for name, prefix in ducks.items():
            support_windows(run, tr, case, rows, name, prefix)
    return target


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("run", type=Path)
    cli.add_argument("--stride", type=int, default=5)
    cli.add_argument("--interval-ms", type=float, help="sample actual outer endpoints at a uniform physical interval")
    cli.add_argument("--duck-window-ms", nargs=2, type=float, metavar=("BEGIN", "END"),
                     help="query every accepted configuration in this interval for solid contact on the duck")
    args = cli.parse_args()
    if args.stride < 1:
        cli.error("--stride must be positive")
    print(sample_contacts(args.run.resolve(), args.stride, args.duck_window_ms, args.interval_ms))
