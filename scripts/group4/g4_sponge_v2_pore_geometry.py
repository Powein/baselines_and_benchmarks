"""Measure open porosity and through-throats in the central cylinder of the dry P1 foam."""
import argparse
from pathlib import Path

import numpy as np
from scipy.ndimage import distance_transform_edt, label

from sphbench.io import save_json, sha256


def voxelize(points, cells, step):
    # The vertical padding holds two reservoirs beyond the upper and lower faces.
    lower = np.floor((points.min(axis=0)-[1., 6., 1.])/step).astype(int)
    upper = np.ceil((points.max(axis=0)+[1., 6., 1.])/step).astype(int)
    axes = [step*np.arange(lo,hi+1) for lo,hi in zip(lower,upper)]
    solid = np.zeros(tuple(len(a) for a in axes), bool)
    q = points/step-lower
    tetrahedra = q[cells]
    inverse = np.linalg.inv(tetrahedra[:,1:]-tetrahedra[:,:1])
    for tet, inv in zip(tetrahedra,inverse):
        lo = np.ceil(tet.min(axis=0)-1e-10).astype(int)
        hi = np.floor(tet.max(axis=0)+1e-10).astype(int)
        if (hi<lo).any():
            continue
        box = tuple(slice(i,j+1) for i,j in zip(lo,hi))
        ijk = np.ogrid[box]
        delta = [axis-origin for axis,origin in zip(ijk,tet[0])]
        bary = [sum(d*coef for d,coef in zip(delta,col)) for col in inv.T]
        solid[box] |= (bary[0] >= -1e-10) & (bary[1] >= -1e-10) & (bary[2] >= -1e-10) & (sum(bary) <= 1+1e-10)
    return axes, solid


def measure(points, cells, step, radius, probe_radius):
    (x,y,z), solid = voxelize(points,cells,step)
    clearance = step*distance_transform_edt(~solid)
    disk = (x[:,None]**2+z[None,:]**2 <= radius**2)[:,None,:]
    slab = disk & ((y >= points[:,1].min()) & (y <= points[:,1].max()))[None,:,None]
    pore = slab & ~solid

    def spanning(probe):
        components, _ = label((clearance >= probe) & ~solid & disk)
        both = np.intersect1d(components[:,0,:],components[:,-1,:])
        return components, both[both>0]

    components, both = spanning(probe_radius)
    passable = np.isin(components,both) & pore
    pore_count = pore.sum()
    clear_count = (pore & (clearance>=probe_radius)).sum()
    # Centres can translate along face-connected voxels between reservoirs,
    # staying within the cylinder throughout. They cannot bypass the outer rim.
    low, high = 0., radius
    for _ in range(12):
        trial = (low+high)/2
        _, labels = spanning(trial)
        if len(labels):
            low = trial
        else:
            high = trial
    return dict(voxel_mm=step,porosity=pore_count/slab.sum(),
                central_pore_volume_mm3=float(pore_count*step**3),
                through_accessible_fraction_of_all_pore=passable.sum()/pore_count if pore_count else None,
                through_accessible_fraction_of_clear_pore=passable.sum()/clear_count if clear_count else None,
                widest_through_sphere_diameter_mm=low*2,
                volume_raster_over_exact_solid=float(solid.sum()*step**3/
                    (np.abs(np.linalg.det(points[cells[:,1:]]-points[cells[:,:1]])).sum()/6)))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("asset",type=Path)
    cli.add_argument("out",type=Path)
    cli.add_argument("--voxel-mm",type=float,nargs="+",default=[.40,.25])
    cli.add_argument("--radius-mm",type=float,default=25.)
    cli.add_argument("--probe-radius-mm",type=float,default=.33)
    args = cli.parse_args()
    if min(*args.voxel_mm,args.radius_mm,args.probe_radius_mm) <= 0:
        cli.error("Sampling lengths must be positive")
    with np.load(args.asset,allow_pickle=False) as mesh:
        points,cells = mesh["x"]*1000,mesh["tets"]
    result = dict(asset_sha256=sha256(args.asset),cylinder_radius_mm=args.radius_mm,
                  test_sphere_radius_mm=args.probe_radius_mm,
                  method="P1 barycentric voxel occupancy, Euclidean distance to occupied centres, six-connected paths joining both exterior reservoirs",
                  values=[measure(points,cells,s,args.radius_mm,args.probe_radius_mm) for s in args.voxel_mm])
    save_json(args.out,result)
    print(result)
