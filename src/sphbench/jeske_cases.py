"""SI adaptations of the three pinned JWL+23 scene files. Y is vertical."""
from pathlib import Path

import numpy as np

from .catalog_defaults import drain, nozzle, scene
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
