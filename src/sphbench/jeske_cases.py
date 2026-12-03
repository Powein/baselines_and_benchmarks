"""SI adaptations of the three pinned JWL+23 scene files. Y is vertical."""
from pathlib import Path

import numpy as np

from .catalog_defaults import disk_capacity, drain, nozzle, scene
from .io import read_json


def paper_scene(builder, paper_name, resolution, length, widths, clocks, duration, bounds, origin, arms, probes, views):
    """Scale positions by L and time by sqrt(L), preserving gravitational Froude number."""
    ref = Path(builder).parents[1] / "external_refs" / "jeske23" / f"SurfaceTension_{paper_name}_JWL+23.json"
    upstream = read_json(ref)
    config, material = upstream["Configuration"], upstream["Materials"][0]
    ports = upstream["Emitters"]
    # SceneLoader reads width as uint32; Emitter.cpp uses width * particleRadius.
    radius = int(ports[0]["width"]) * config["particleRadius"] * length
    diameters = [2 * radius / width for width in widths]
    spec = scene(Path(builder).stem, f"Jeske et al. 2023, {paper_name}", resolution, diameters,
                 clocks, duration, bounds, arms, probes)
    dx = spec["resolutions"][resolution]["diameter"]
    settings = dict(length_m=length, time_s=length**.5, kernel=config["kernel"],
                    DFSPH=config["DFSPH"], max_native_dt=config["timeStepSize"],
                    generated_nozzles=[], jeske23={k: v for k, v in material["Jeske et al. 2023"].items()
                                                   if k != "surfaceTensionMode"},
                    akinci13=dict(surfaceTension=.05, surfaceTensionBoundary=.01))
    spec["external_baselines"] = {"splishsplash": settings}
    for i, port in enumerate(ports):
        angle = port["rotationAngle"] * np.sign(port["rotationAxis"][2])
        normal = np.array([np.cos(angle), np.sin(angle), 0.])
        normal[np.abs(normal) < 1.e-6] = 0.
        position = (np.array(port["translation"]) - origin) * length
        name = f"port{i+1}"
        nozzle(spec, name, dx, position.tolist(), normal, port["velocity"] * length**.5, radius)
        # The upstream auto-generated nozzle has length 4.5 dx, inner radius
        # 1.125 (a + dx), and a slightly tapered closed back. Use its inner bore.
        height = 4.5 * dx
        bore = 1.125 * (radius + dx)
        spec["solids"][-1].update(radius=bore, outer_radius=1.1994*bore, height=1.1*height,
                                  cap_thickness_m=.1*height, sections=40,
                                  center=(position - .05*height*normal).tolist())
        settings["generated_nozzles"].append(name)
    drain(spec, *bounds)
    spec["visualization"].update(views=views, comparison_views=views, fit_active=False, playback_s=3.)
    return spec


def extended_window(spec, duration, *, speeds=None, bounds=None):
    """Keep the stage, emitter pools, outflow and physical-time camera in step."""
    fields = {"stages.0.duration_s": duration, "outflows.0.t_end": duration,
              "visualization.keyframe_times_s": [duration*f/5 for f in range(6)],
              "visualization.playback_s": 6.}
    for i, emitter in enumerate(spec["emitters"]):
        speed = speeds[i] if speeds is not None else np.linalg.norm(emitter["velocity"])
        fields[f"emitters.{i}.t_end"] = duration
        fields[f"fluid.{i}.slots"] = disk_capacity(emitter["spacing"], emitter["p1"], duration, speed)
        if speeds is not None:
            fields[f"emitters.{i}.velocity"] = (np.asarray(emitter["normal"])*speed).tolist()
    if bounds is not None:
        fields.update({"outflows.0.min": bounds[0], "outflows.0.max": bounds[1],
                       "visualization.bounds_m": bounds})
    return fields


def water_bell(builder, resolution, *, duration=.12, lower_y=-.048):
    center_y = (2.9187259674072266 + 2.017160654067993) / 2
    return paper_scene(builder, "WaterBell", resolution, .0225, [9, 13, 17], [.0012, .0008, .0006],
                       duration, [[-.042, lower_y, -.042], [.042, .019, .042]], [0, center_y, 0],
                       {"reference": {}}, {"opposed_bell": {"impact_y_m": 0., "jet_radius_m": .0054}}, ["slice_xy", "iso"])
