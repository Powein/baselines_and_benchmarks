import math

from sphbench.jeske_cases import water_bell


def build_case(resolution):
    spec = water_bell(__file__, resolution)
    arms = spec["arms"]
    viscosity = "external_baselines.splishsplash.jeske23.surfaceTensionViscosity"
    arms["v005"] = {viscosity: .005}
    arms["v000"] = {viscosity: 0.}
    top, bottom = spec["emitters"]
    dx = bottom["spacing"]
    speed = bottom["velocity"][1]
    half_gap = (top["origin"][1] - bottom["origin"][1]) / 2
    # Preserve total inlet flux and equalize the two Bernoulli speeds at mid-gap.
    shift = abs(spec["physics"]["gravity"]) * half_gap / speed
    duration = spec["stages"][0]["duration_s"]
    original_layers = math.ceil(duration * speed / dx) + 1
    layer_count = spec["fluid"][1]["slots"] // original_layers
    # With equal outlet areas, the momentum flux is proportional to u_out*u_mid.
    # Equating this flux instead of the centre speed requires half the speed shift.
    for name, delta in (("balanced", shift), ("momentum", shift/2)):
        balance = {"emitters.0.velocity.1": -(speed-delta), "emitters.1.velocity.1": speed+delta,
                   "fluid.1.slots": layer_count * (math.ceil(duration * (speed+delta) / dx) + 1)}
        if name == "balanced":
            arms[name] = balance
        arms[name+"_g28_nu200"] = {**balance, "physics.surface_tension": .28, "physics.nu": 2e-4,
                                   "emitters.0.clearance": .42*dx, "emitters.1.clearance": .42*dx}
    arms["momentum_g18_nu050"] = {**arms["momentum_g28_nu200"],
                                  "physics.surface_tension": .18, "physics.nu": 5e-5}
    return spec
