"""Small P1 reference integrator for the normal adhesion experiment (SI, CPU)."""
import json
from pathlib import Path
import platform
import sys

import ipctk as ipc
import numpy as np
import scipy
from scipy import sparse
from scipy.sparse.linalg import cg, spsolve


class Elastic:
    """Compressible log-J Neo-Hookean energy, analytic gradient and tangent."""
    def __init__(self, data):
        self.tet = t = data["tets"]
        rest = data["x_ref"][t]
        dm = (rest[:, 1:] - rest[:, :1]).transpose(0, 2, 1)
        self.vol = np.linalg.det(dm)/6
        self.G = np.vstack((-np.ones(3), np.eye(3))) @ np.linalg.inv(dm)
        E, nu = data["tet_young"], data["tet_poisson"]
        self.mu = E/(2*(1+nu))
        self.lam = 2*self.mu*nu/(1-2*nu)
        indices = (3*t[..., None] + np.arange(3)).reshape(-1, 12)
        self.row = np.repeat(indices, 12, axis=1).ravel()
        self.col = np.tile(indices, (1, 12)).ravel()
        self.constant = np.einsum("k,kai,kbi,uv->kaubv", self.mu, self.G, self.G, np.eye(3))

    def deformation(self, x):
        return x[self.tet].transpose(0, 2, 1) @ self.G

    def evaluate(self, x, derivatives):
        f = self.deformation(x)
        logj = np.log(np.linalg.det(f))
        energy = self.vol @ (.5*self.mu*((f*f).sum(axis=(1, 2))-3-2*logj) + .5*self.lam*logj**2)
        if not derivatives:
            return energy
        b = self.G @ np.linalg.inv(f)
        c = self.lam*logj-self.mu
        local = (self.mu[:, None, None]*(self.G @ f.transpose(0, 2, 1)) + c[:, None, None]*b)
        grad = np.zeros_like(x)
        np.add.at(grad, self.tet, self.vol[:, None, None]*local)
        blocks = self.constant + np.einsum("k,kai,kbj->kaibj", self.lam, b, b)
        blocks -= np.einsum("k,kaj,kbi->kaibj", c, b, b)
        values = (blocks.reshape(-1, 144)*self.vol[:, None]).ravel()
        hess = sparse.coo_matrix((values, (self.row, self.col)), shape=(x.size, x.size)).tocsc()
        return energy, grad.ravel(), hess


def positive_segment(a, b):
    """Conservative sufficient check: all four Bernstein coefficients of det F > 0."""
    def mixed(u, v):
        return (np.sum(np.cross(u[:, 0], u[:, 1])*v[:, 2], axis=1)
                + np.sum(np.cross(u[:, 1], u[:, 2])*v[:, 0], axis=1)
                + np.sum(np.cross(u[:, 2], u[:, 0])*v[:, 1], axis=1))
    return (np.all(np.linalg.det(a) > 0) and np.all(np.linalg.det(b) > 0)
            and np.all(mixed(a, b) > 0) and np.all(mixed(b, a) > 0))


class RejectedStep(RuntimeError):
    pass


def direction(h, g):
    """Use a checked iterative solve for large systems, falling back to sparse LU."""
    if len(g) >= 1000 and np.all(h.diagonal() > 0):
        p, status = cg(h, -g, M=sparse.diags(1/h.diagonal()), rtol=1e-9, maxiter=250)
        if status == 0 and g @ p < 0 and np.linalg.norm(h @ p + g) <= 1e-8*np.linalg.norm(g):
            return p
    return spsolve(h, -g)


class Stepper:
    def __init__(self, data, config):
        self.cfg = config
        self.elastic = Elastic(data)
        faces = data["surface"]
        self.mesh = ipc.CollisionMesh.build_from_full_mesh(data["x_ref"], ipc.edges(faces), faces)
        self.ccd = ipc.TightInclusionCCD(tolerance=config["ccd_tol"])
        # Check the actual saved chord separately. The Newton path may curve
        # around contact even when the chord through its endpoints intersects.
        self.chord_ccd = ipc.TightInclusionCCD(tolerance=min(config["ccd_tol"], 1e-10),
                                              conservative_rescaling=1.)
        if ipc.has_intersections(self.mesh, self.mesh.vertices(data["x_initial"])):
            raise ValueError("Initial surface intersection")
        h = config["dhat"]
        barrier = ipc.BarrierPotential(h, config["barrier_stiffness_Pa"], True)
        pair = ipc.VertexVertexNormalCollision(0, 1)
        pressure = barrier.gradient(pair, np.array([0., 0., 0., h/2, 0., 0.]))[0]
        if not np.isclose(pressure, config["half_gap_pressure_Pa"], rtol=1e-12, atol=0):
            raise ValueError("IPC Toolkit half-gap pressure does not match IR material calibration")
        improved = ipc.NormalCollisions.IMPROVED_MAX_APPROX
        self.terms = [(self.mesh, h, barrier, improved)]
        if config["eps_c"]:
            adhesive = self.mesh
            if config.get("between_bodies", False):
                # A wide adhesion radius must not glue nearby facets within a ball.
                # Leave barrier and CCD on the original, unfiltered mesh.
                adhesive = ipc.CollisionMesh.build_from_full_mesh(data["x_ref"], ipc.edges(faces), faces)
                groups = data["body_id"][adhesive.to_full_vertex_id()]
                adhesive.can_collide = ipc.make_vertex_patches_filter(groups)
            mode = dict(improved=improved, ipc=ipc.NormalCollisions.IPC)[config.get("adhesion_set", "improved")]
            attraction = ipc.NormalAdhesionPotential(
                config["dhat_p"], config["dhat_a"], config["Y"], config["eps_c"])
            self.terms.append((adhesive, config["dhat_a"], attraction, mode))
        self.nodal_mass = data["mass"][:, None]
        self.free = np.flatnonzero(np.repeat(~data["fixed"].astype(bool), 3))

    def evaluate(self, x, predicted, derivatives):
        delta = x-predicted
        energy = .5*np.sum(self.mass*delta**2)
        if derivatives:
            value, g, h = self.elastic.evaluate(x, True)
            energy += value
            g += (self.mass*delta).ravel()
            h += self.inertia
        else:
            energy += self.elastic.evaluate(x, False)
        for mesh, distance, potential, mode in self.terms:
            skin = mesh.vertices(x)
            contacts = ipc.NormalCollisions()
            contacts.use_area_weighting = True
            contacts.collision_set_type = mode
            contacts.build(mesh, skin, distance)
            if contacts.empty():
                continue
            args = (contacts, mesh, skin)
            energy += potential(*args)
            if derivatives:
                g += mesh.to_full_dof(potential.gradient(*args))
                h += mesh.to_full_dof(potential.hessian(*args, ipc.PSDProjectionMethod.CLAMP))
        if derivatives:
            return energy, g[self.free], h[self.free, :][:, self.free]
        return energy

    def check_chord(self, previous, x):
        if not positive_segment(self.elastic.deformation(previous), self.elastic.deformation(x)):
            raise RejectedStep("Nonpositive determinant bound on accepted chord")
        if not ipc.is_step_collision_free(self.mesh, self.mesh.vertices(previous), self.mesh.vertices(x),
                                          narrow_phase_ccd=self.chord_ccd):
            raise RejectedStep("CCD on accepted chord")

    def advance(self, previous, velocity, dt):
        self.dt = dt
        self.mass = self.nodal_mass/dt**2
        self.inertia = sparse.diags(np.repeat(self.mass, 3), format="csc")
        predicted = previous + self.dt*velocity
        predicted[:, 1] += self.dt**2*self.cfg["gravity"]
        x = previous.copy()
        for iteration in range(self.cfg["max_newton"]):
            energy, g, h = self.evaluate(x, predicted, True)
            p = np.zeros(x.size)
            p[self.free] = direction(h, g)
            speed = np.max(np.abs(p))/self.dt
            if not np.isfinite([energy, speed]).all():
                raise RuntimeError("Non-finite energy or direction")
            if speed < self.cfg["newton_tol"]:
                self.check_chord(previous, x)
                return x, iteration, speed
            slope = g @ p[self.free]
            if slope >= 0:
                raise RejectedStep("Non-descent Newton direction")
            step = p.reshape(x.shape)
            alpha = ipc.compute_collision_free_stepsize(self.mesh, self.mesh.vertices(x),
                self.mesh.vertices(x+step), narrow_phase_ccd=self.ccd)
            f = self.elastic.deformation(x)
            while alpha > 1e-12:
                candidate = x + alpha*step
                if positive_segment(f, self.elastic.deformation(candidate)):
                    trial = self.evaluate(candidate, predicted, False)
                    if trial < energy and trial <= energy + 1e-4*alpha*slope:
                        x = candidate
                        break
                alpha *= .5
            else:
                raise RejectedStep(f"Line search failed at iteration {iteration} ({speed:g} m/s)")
        raise RejectedStep("Newton iteration limit")


def solve():
    config = json.loads(Path("driver.json").read_text(encoding="utf-8"))
    ipc.set_num_threads(config["threads"])
    with np.load("initial.npz") as data:
        solver = Stepper(data, config)
        x, v = data["x_initial"], data["v_initial"]
    frames = Path("frames")
    frames.mkdir()
    np.savez(frames/"frame_00000000.npz", x=x, v=v, t_s=0., outer=True)
    t, segment = 0., 0
    for i in range(1, config["steps"]+1):
        end = i*config["dt_s"]
        targets = [end]
        retries = 0
        while targets:
            goal = targets.pop()
            try:
                y, iters, speed = solver.advance(x, v, goal-t)
            except RejectedStep as exc:
                print(f"reject start={t} end={goal} reason={exc}")
                if retries >= config["max_step_retries"]:
                    raise
                retries += 1
                targets.extend([goal, (t+goal)/2])
                continue
            x, v, t = y, (y-x)/(goal-t), goal
            segment += 1
            np.savez(frames/"pending.npz", x=x, v=v, t_s=t, outer=t==end,
                     iterations=iters, correction_m_s=speed)
            (frames/"pending.npz").rename(frames/f"frame_{segment:08d}.npz")
            print(f"step={i} segment={segment} time={t} iters={iters} correction={speed:.6g} m/s")


if __name__ == "__main__":
    if ipc.__version__ != "1.6.1":
        raise RuntimeError("Expected ipctk==1.6.1")
    if sys.argv[1:] == ["--version"]:
        print(json.dumps(dict(executable=ipc.__file__, ipctk=ipc.__version__, numpy=np.__version__,
                              scipy=scipy.__version__, python_version=platform.python_version(),
                              backend="CPU / IPC Toolkit normal adhesion with P1 reference integrator")))
    else:
        solve()
