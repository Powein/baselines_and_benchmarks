import math

from sphbench.jeske_cases import extended_window, water_bell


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
    def split(delta):
        return {"emitters.0.velocity.1": -(speed-delta), "emitters.1.velocity.1": speed+delta,
                "fluid.1.slots": layer_count * (math.ceil(duration * (speed+delta) / dx) + 1)}

    arms["balanced"] = split(shift)
    for arm, delta, gamma, nu, clearance in (("balanced_g28_nu200", shift, .28, 2e-4, .42),
                                             ("momentum_g28_nu200", shift/2, .28, 2e-4, .42),
                                             ("momentum_g18_nu050", shift/2, .18, 5e-5, .42),
                                             ("trim_g18_nu050", .75*shift, .18, 5e-5, .40)):
        arms[arm] = {**split(delta), "physics.surface_tension": gamma, "physics.nu": nu,
                     "emitters.0.clearance": clearance*dx, "emitters.1.clearance": clearance*dx}
    bounds = [[-.060, -.120, -.060], [.060, .019, .060]]
    long = extended_window(spec, .24, speeds=(speed-shift, speed+shift), bounds=bounds)
    long.update({"emitters.0.clearance": .40*dx, "emitters.1.clearance": .40*dx})
    arms["long_high"] = {**long, "physics.surface_tension": .22, "physics.nu": 1e-4}
    arms["long_low"] = {**long, viscosity: 0.}
    arms["long_v005"] = {**long, viscosity: .005}
    arms["long_fixed_gamma"] = {**arms["long_high"], "physics.nu": 1e-6}
    tension = "external_baselines.splishsplash.jeske23.surfaceTension"
    for coefficient in (12000, 15000, 20000):
        arms[f"long_t{coefficient}"] = {**long, tension: float(coefficient)}
    equal = extended_window(spec, .24, speeds=(speed, speed), bounds=bounds)
    arms["long_equal"] = {**long, **equal}
    arms["long_t12000_equal"] = {**arms["long_t12000"], **equal}
    arms["long_t12000_v005"] = {**arms["long_t12000"], viscosity: .005}
    # Carry the radius-matched high-viscosity pair in a single, identical input.
    # Free fall from the old 225.6 ms front predicts -334 mm at 336 ms.
    deep = extended_window(spec, .336, speeds=(speed-shift, speed+shift),
                           bounds=[[-.060, -.336, -.060], [.060, .019, .060]])
    arms["extended_high"] = {**arms["long_high"], **deep, tension: 12000.}
    return spec
