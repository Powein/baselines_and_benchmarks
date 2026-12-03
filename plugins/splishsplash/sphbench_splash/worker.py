"""Run with the external interpreter. Only NumPy and the pinned wheel are imported."""
import csv
import json
from importlib.metadata import version
from pathlib import Path
import sys

import numpy as np
import pysplishsplash as sph


def load(name):
    return json.loads(Path(name).read_text(encoding="utf-8"))


def save(name, value):
    Path(name).write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def parameters(obj):
    getters = {"FLOAT": obj.getValueFloat, "DOUBLE": obj.getValueFloat, "UINT32": obj.getValueUInt,
               "INT32": obj.getValueInt, "BOOL": obj.getValueBool, "ENUM": obj.getValueInt}
    return {obj.getName(i): getters[obj.getType(i).name](i) for i in range(obj.numParameters())
            if obj.getType(i).name in getters}


def simulate():
    job, scene = load("driver.json"), load("scene.json")
    config = scene["Configuration"]
    base = sph.Exec.SimulatorBase()
    base.init(sceneFile=str(Path("scene.json").resolve()), outputDir=str(Path("output").resolve()),
              useCache=False, useGui=False, initialPause=False, stopAt=config["stopAt"])
    base.initSimulation()
    # createEmitters() silently appends extra rigid meshes. The bundle already supplies all walls.
    walls = sph.Exec.SceneConfiguration.getCurrent().getScene().boundaryModels
    auto = [i for i in range(len(walls)) if Path(walls[i].meshFile).name in ("EmitterCylinder.obj", "EmitterBox.obj")]
    if len(auto) != len(scene["Emitters"]):
        raise ValueError("Unexpected auto-generated emitter walls")
    for i in reversed(auto):
        del walls[i]
    sim, tm = sph.Simulation.getCurrent(), sph.TimeManager.getCurrent()
    fluid = sim.getFluidModel(0)
    force = fluid.getSurfaceTensionBase()
    actual = parameters(force)
    if force.getMethodName() != job["method"] or not all(
        key in actual and np.isclose(actual[key], value, rtol=2e-6, atol=1e-12)
        for key, value in scene["Materials"][0][job["method"]].items()
    ):
        raise ValueError(f"Effective surface model differs from scene: {force.getMethodName()} {actual}")
    fields = {key: np.asarray(fluid.getFieldBuffer(key)) for key in ("position", "velocity", "density", "id", "object_id", "state")}
    total = fluid.numParticles()
    initial = np.load("initial_slots.npy", allow_pickle=False)
    if len(initial) != fluid.numActiveParticles():
        raise ValueError("Partio initial count differs from the bundle")
    if len(initial):
        with np.load("initial_state.npz") as data:
            ids = fields["id"][:len(initial)]
            if not np.allclose(fields["position"][:len(initial)], data["position"][ids], atol=1e-7, rtol=2e-6):
                raise ValueError("Partio initial positions differ from the immutable input")
            # SimulatorBase overwrites velocities read from a Partio file with the model rigid velocity.
            fields["velocity"][:len(initial)] = data["velocity"][ids]
    dtype = fields["position"].dtype
    effective = dict(method=force.getMethodName(), material=actual, pressure=parameters(sim.getTimeStep()),
                     simulation=parameters(sim), density0=fluid.getDensity0(),
                     particle_mass_kg=fluid.getMass(0)*job["length_m"]**3, native_dtype=dtype.name,
                     particle_radius=sim.getParticleRadius(), gravity=sim.getVec3ValueReal(sim.GRAVITATION).tolist(),
                     explicit_walls=[walls[i].meshFile for i in range(len(walls))])
    save("effective.json", effective)

    emitters = fluid.getEmitterSystem().getEmitters()
    ports = []
    dx = 2*sim.getParticleRadius()
    for i, desc in enumerate(scene["Emitters"]):
        emitter = emitters[i]
        width = desc["width"]
        axis = (np.arange(width)-(width-1)/2)*dx
        layer_count = int(np.sum(axis[:, None]**2+axis**2 <= (width*dx/2)**2*(1+1e-8)))
        ports.append((emitter, np.asarray(emitter.getRotation())[:, 0], layer_count))
    due = [e.getNextEmitTime() for e, _, _ in ports]
    serial = np.full(total, -1, dtype=np.int64)
    serial[:len(initial)] = np.arange(len(initial))
    source = np.full(total, -1, dtype=np.int32)
    birth_step = np.zeros(total, dtype=np.int64)
    following, step = len(initial), 0
    substeps, steps = job["substeps"], job["outer_steps"]
    h = job["outer_dt_s"]/job["time_s"]/substeps
    folder = Path("frames")
    folder.mkdir()
    # Read the wheel's completed-iteration counters after every native substep.
    pressure = sim.getTimeStep()
    counters = [(obj, i) for obj, names in ((pressure, ("iterations", "iterationsV")),
                                            (force, ("surfaceTensionIterations",)))
                for name in names for i in range(obj.numParameters()) if obj.getName(i) == name]
    iteration_rows = []

    def record(outer):
        n = fluid.numActiveParticles()
        ids = fields["id"][:n]
        if np.any(serial[ids] < 0):
            raise ValueError("Missing source identity for native particle")
        target = folder / f"frame_{outer:06d}.npz"
        with target.with_suffix(".tmp").open("wb") as f:
            np.savez(f, native_time=tm.getTime(), native_id=ids, serial=serial[ids], source=source[ids],
                     object_id=fields["object_id"][:n], x=fields["position"][:n],
                     v=fields["velocity"][:n], rho=fields["density"][:n], density_valid=birth_step[ids] < step)
        target.with_suffix(".tmp").replace(target)

    def accepted():
        nonlocal step, following
        step += 1
        now = tm.getTime()
        iteration_rows.append([step, now*job["time_s"], *(obj.getValueUInt(i) for obj, i in counters)])
        if abs(now - step*h) > 4*np.finfo(dtype).eps*max(abs(now), h):
            raise ValueError(f"Unexpected native time at step {step}: {now}")
        n = fluid.numActiveParticles()
        # A native id can be recycled at the opposite inlet within a single step.
        # Emitter.cpp places each new layer at origin + (t_end - t_due) * velocity.
        for i, (emitter, normal, layer_count) in enumerate(ports):
            next_due = emitter.getNextEmitTime()
            if next_due == due[i]:
                continue
            rows = np.flatnonzero((fields["state"][:n] == 1) &
                                  (fields["object_id"][:n] == len(scene["FluidModels"])+i))
            rel = fields["position"][rows] - emitter.getPosition()
            axial = rel @ normal
            new = rows[np.abs(axial - (now-due[i])*emitter.getVelocity()) <= dx*2e-4]
            if len(new) != layer_count:
                raise ValueError(f"Emitter {i} at {now}: expected {layer_count} births, identified {len(new)}")
            ids = fields["id"][new]
            serial[ids] = np.arange(following, following+len(ids))
            birth_step[ids] = step
            source[ids] = i
            following += len(ids)
            due[i] = next_due
        if step % substeps == 0:
            record(step//substeps)
        if step == steps*substeps:
            base.setValueFloat(base.STOP_AT, now-.5*h)
        else:
            tm.setTimeStepSize((step+1)*h-now)

    record(0)
    tm.setTimeStepSize(h)
    base.addTimeStepCB(accepted)
    base.runSimulation()  # performs deferred boundary- and neighborhood-search initialization
    if step != steps*substeps:
        raise ValueError(f"Incomplete external clock: {step} / {steps*substeps}")
    with Path("iterations.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["native_step", "time_s", *(obj.getName(i) for obj, i in counters)])
        writer.writerows(iteration_rows)
    save("native_counts.json", dict(native_steps=step, observed_births=following-len(initial),
         allocated_by_emitters=fluid.getEmitterSystem().numEmittedParticles(),
         reuse_candidates_consumed=fluid.getEmitterSystem().numReusedParticles()))
    base.cleanup()


if __name__ == "__main__":
    release = version("pysplishsplash")
    if release != "3.0.0":
        raise ValueError(f"Expected pysplishsplash 3.0.0, found {release}")
    if "--version" in sys.argv:
        print(json.dumps(dict(version=release, executable=sph.__file__, numpy=np.__version__)))
    else:
        simulate()
