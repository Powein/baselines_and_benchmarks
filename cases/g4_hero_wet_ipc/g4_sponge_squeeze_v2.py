"""A closed Y-up glass-fronted press with a welded screen and two free rubber ducks."""
from pathlib import Path

import numpy as np
import trimesh

from sphbench.catalog_defaults import scene, wall


def chamber():
    # All dimensions in this construction are mm. Successive rings run from the
    # inset disk up the cylindrical riser, across the apron, up the walls, and in to the lid.
    edge = np.linspace(-46., 46., 13)[:-1]
    square = np.concatenate([np.column_stack((np.full_like(edge, 46.), edge)),
                             np.column_stack((-edge, np.full_like(edge, 46.))),
                             np.column_stack((np.full_like(edge, -46.), -edge)),
                             np.column_stack((edge, np.full_like(edge, -46.)))])
    unit = square / np.linalg.norm(square, axis=1)[:, None]
    n = len(unit)
    lip, roof = 5.5, 97.5
    levels = [(r*unit, 0.) for r in (5.2, 10.4, 15.6, 20.8, 26.)]
    levels.append((26.*unit, lip))
    levels += [((1-f)*26.*unit + f*square, lip) for f in (.25, .50, .75, 1.)]
    walls_begin = len(levels)-1
    levels += [(square, y) for y in np.linspace(lip, roof, 13)[1:]]
    walls_end = len(levels)-1
    levels += [(square*f, roof) for f in (.8, .6, .4, .2)]
    vertices = np.vstack(([[0., 0., 0.]], *(np.column_stack((q[:, 0], np.full(n, y), q[:, 1]))
                                             for q, y in levels), [[0., roof, 0.]]))
    porcelain, glass = [], []
    for i in range(n):
        j = (i+1) % n
        porcelain.append([0, 1+j, 1+i])
        for k in range(len(levels)-1):
            a, b = 1+k*n+i, 1+k*n+j
            front = walls_begin <= k < walls_end and square[i, 1] == square[j, 1] == 46.
            target = glass if front else porcelain
            target.extend([[a, b, b+n], [a, b+n, a+n]])
        last = 1+(len(levels)-1)*n
        porcelain.append([last+i, last+j, len(vertices)-1])
    groups = []
    for name, faces, coat in (("chamber", porcelain, 0), ("glass_front", glass, 6)):
        used, local = np.unique(faces, return_inverse=True)
        groups.append(wall(name, "mesh", vertices=(vertices[used]*.001).tolist(),
                           faces=local.reshape(-1, 3).tolist(), coating_id=coat))
    return groups


def screen():
    # Each aperture contributes four rounded strips. Neighbouring tiles share
    # the two wire crests exactly, including at every welded orthogonal crossing.
    count, half, wire = 11, 45.68/11, .82
    angles = np.deg2rad([90*q+d for q in range(4) for d in (0, 34, 45, 56)])
    ray = np.column_stack((np.cos(angles), np.sin(angles)))
    square = ray*(half/np.abs(ray).max(axis=1))[:, None]

    def aperture(inset):
        radius = .85
        core = half-inset-radius
        lo, hi = np.zeros(len(ray)), np.full(len(ray), 2*half)
        for _ in range(36):
            mid = (lo+hi)/2
            v = np.abs(ray*mid[:, None])-core
            outside = np.linalg.norm(np.maximum(v, 0.), axis=1) > radius
            hi, lo = np.where(outside, mid, hi), np.where(outside, lo, mid)
        return ray*((lo+hi)/2)[:, None]

    shoulder, side = aperture(.70*wire), aperture(wire)
    rings = ((square, wire), (shoulder, .70*wire), (side, 0.),
             (shoulder, -.70*wire), (square, -wire))
    vertices, faces = [], []
    size = len(ray)
    for i, j in np.ndindex(count, count):
        center = (np.array([i, j])+.5-count*.5)*(2*half)
        start = len(vertices)
        for ring, y in rings:
            for x, z in ring+center:
                vertices.append([x, 58.25+y, z])
        for k in range(size):
            a, b = start+k, start+(k+1) % size
            for d in range(4):
                u, v = a+d*size, b+d*size
                faces.extend([[u, u+size, v+size], [u, v+size, v]])
            # Close the outside cut ends once. Internal tile boundaries are welded.
            mid = (square[k]+square[(k+1) % size])/2
            if any(abs(abs(mid[q])-half) < 1e-8 and
                   (i, j)[q] == (count-1 if mid[q] > 0. else 0) for q in (0, 1)):
                faces.extend([[a, b, b+4*size], [a, b+4*size, a+4*size]])
    mesh = trimesh.Trimesh(np.round(vertices, 8), faces)
    mesh.fix_normals()
    if not mesh.is_volume or mesh.euler_number != 2-2*count**2:
        raise ValueError("Welded screen apertures are not a single closed wire network")
    return wall("wire_screen", "mesh", vertices=(mesh.vertices*.001).tolist(), faces=mesh.faces.tolist(),
                coating_id=2)


def rain():
    # Seed three rotated layers, then displace each drop in all three directions
    # while preserving clearance from all the other drops and the two solids.
    rng = np.random.default_rng(492)
    pitch = 7.05
    centers, sizes = [], []
    radii = np.array([2.51, 2.80, 3.04])
    for layer, (y, angle) in enumerate(((77.1, .26), (83.55, .78), (90.0, 1.49))):
        c, s = np.cos(angle), np.sin(angle)
        for i in range(-5, 6):
            for j in range(-5, 6):
                u, v = (i+.5*(j % 2))*pitch, .5*np.sqrt(3)*j*pitch
                if np.hypot(u, v) > 31.3:
                    continue
                jitter = rng.uniform(-.20, .20, 3)
                p = np.array([c*u-s*v, y, s*u+c*v]) + jitter
                centers.append(p)
                sizes.append((i+2*j+layer) % 3)
    centers, sizes = np.array(centers), np.array(sizes)
    for _ in range(10):
        for i in rng.permutation(len(centers)):
            q = centers[i]+rng.uniform(-1.05, 1.05, 3)
            r = radii[sizes[i]]
            if np.hypot(q[0], q[2]) > 32.0 or not 74.0+r < q[1] < 93.8-r:
                continue
            distance = np.linalg.norm(centers-q, axis=1)
            distance[i] = np.inf
            if np.all(distance > radii[sizes]+r+.25):
                centers[i] = q
    return [dict(name=f"rain_{name}", shape="spheres", radius=r*.001, centers=(centers[sizes == i]*.001).tolist(),
                 velocity_m_s=[0., -.24, 0.])
            for i, (name, r) in enumerate(zip(("small", "medium", "large"), radii))]


def build_case(resolution):
    arms = {"with_surface_tension": {}, "no_surface_tension": {"physics.surface_tension": 0.}}
    bounds = [[-.047, -.001, -.047], [.047, .099, .047]]
    probes = {"sponge_squeeze": dict(sponge="sponge", platen="platen", rack_top_y_m=.05907,
                                     rack_bottom_y_m=.05743, well_radius_m=.026, well_lip_y_m=.0055,
                                     chamber_half_width_m=.046, roof_y_m=.0975),
              "screen_drainage": dict(screen="wire_screen", rack_bottom_y_m=.05743, crossing_y_m=.035,
                                      fall_floor_y_m=.022, wall_half_width_m=.046, residence_s=.004),
              "wet_ducks": dict(ducks=["duck_large", "duck_small"], floor_y_m=0., well_lip_y_m=.0055,
                                residence_s=.004)}
    s = scene("g4_sponge_squeeze_v2", "Wetted open-cell foam pressed over a welded screen and two free ducks",
              resolution, [.00066, .00063, .00060], [.0005, .0005, .0005], .336, bounds, arms, probes)
    s["physics"]["equilibrium_angles"] = [98., 30., 67., 37., 37., 37., 100.]
    folder = Path(__file__).parent
    sponge = dict(name="sponge", shape="tet_mesh", file=str(folder/"sponge_v2.npz"), coating_id=1,
                  density_kg_m3=650., young_Pa=6200., poisson=.34, translate_m=[0., .05948, 0.])
    ducks = []
    for name, pos, yaw in (("duck_large", [-.0104, .00033, -.0038], 9.),
                           ("duck_small", [.0116, .00033, .0062], 157.)):
        asset = folder/(name+"_v2.npz")
        with np.load(asset, allow_pickle=False) as data:
            paint = data["coating"].tolist()
        ducks.append(dict(name=name, shape="tet_mesh", file=str(asset), coating_id=paint, poisson=.35,
                          density_kg_m3=400., young_Pa=18000., translate_m=pos, rotate_xyz_deg=[0., yaw, 0.]))
    plate = dict(name="platen", shape="box", lo=[-.0355, .0944, -.0355], hi=[.0355, .0960, .0355],
                 cells=[10, 1, 10], young_Pa=2e6, density_kg_m3=1180., poisson=.32, fixed_above_y_m=.0960)
    s["solids"] = [sponge, *ducks, plate, screen(), *chamber()]
    s["fluid"] = rain()
    # Drive only the upper face. Stroke is 31.5 mm, leaving 3.83 mm above the crests.
    # A wet load on the four-millisecond held configuration bisected both 0.25 ms outer steps.
    # On release, 0.5 ms still bisected after the platen had risen 4.2 mm.
    s["stages"] = [
        dict(name=name, duration_s=ms*.001, dt_s=step*.001, prescribed_supports=[
            dict(body="platen", kind="translate", velocity=[0., vy, 0.], origin_m=[0., 0., 0.])])
        for name, ms, step, vy in (
            ("rain", 60, .50, 0.), ("approach", 44, .50, -.45),
            ("squeeze", 16, .25, -.45), ("squeeze_deeper", 6, .125, -.45), ("squeeze_final", 4, .0625, -.45),
            ("hold_entry", 1, .03125, 0.), ("hold_contact", 3, .0625, 0.), ("hold_drain", 8, .125, 0.),
            ("hold", 48, .125, 0.), ("retract_entry", 4, .0625, .30), ("retract_release", 18, .125, .30),
            ("retract_upper", 8, .25, .30), ("retract", 22, .50, .30), ("settle", 94, .50, 0.))]
    colors = dict(sponge="#ffcc32", platen="#f1f0e7", chamber="#f6f4ef", glass_front="#d7eff3",
                  wire_screen="#8e989b", duck_large="#d62625", duck_small="#ee4030")
    colors.update({g["name"]: "#259bc2" for g in s["fluid"]})
    s["visualization"].update(views=["xy", "iso", "slice_xy"], comparison_views=["xy", "slice_xy"],
                              fit_active=False, body_colors=colors, coating_colors={"4": "#ff8536", "5": "#291d20"},
                              body_opacity={"glass_front": .055, "chamber": .12}, material_opacity={"glass_front": .065},
                              keyframe_times_s=[0., .060, .130, .170, .242, .336])
    return s
