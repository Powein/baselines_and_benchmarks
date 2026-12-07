"""Calibrate a CPU candidate on two periodic free surfaces at fixed material volume."""
import argparse
import ctypes
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize

from drop import lattice_sum, pair_zero

LAWS = {
    "D90": dict(model="deficit", support=3., cutoff=.90, deadzone=.05),
    "D94": dict(model="deficit", support=3., cutoff=.94, deadzone=.05),
    "S90": dict(model="deficit", support=2.5, cutoff=.90, deadzone=.05),
    "P90": dict(model="pair", support=2., cutoff=.90, deadzone=0.),
}
ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "runs/surface_followup"


class FlatCell:
    def __init__(self, law):
        self.law = law
        self.width, self.depth = 2, 10
        xyz = np.indices((self.width, self.width, self.depth)).reshape(3,-1).T.astype(float)
        self.bottom = xyz[:,2] == 0
        self.top = xyz[:,2] == self.depth-1
        # Stagger alternate planes and break all remaining lattice symmetries.
        xyz[:, :2] += .5*(xyz[:,2:3] % 2)
        self.anchor = xyz
        self.initial = self.project(np.random.default_rng(2026).normal(0,.04,xyz.shape))
        self.normalization = lattice_sum(law["support"])
        self.q0 = pair_zero()
        self.fn = ctypes.CDLL(str(OUT/"cell.dll")).cell_energy
        fp = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
        d, i = ctypes.c_double, ctypes.c_int
        self.fn.argtypes = [i,fp,d,d,i,d,d,d,d,d,d,i,d,d,fp,fp,fp]
        self.fn.restype = None

    def project(self, array, periodic=False):
        v = array.reshape(-1,3).copy()
        v[:, :2] -= v[:, :2].mean(axis=0)
        if periodic:
            v[:,2] -= v[:,2].mean()
        else:
            for mask in (self.bottom,self.top):
                v[mask,2] -= v[mask,2].mean()
        return v

    def evaluate(self, u, strain, scale, periodic):
        affine = np.exp([strain/2,strain/2,-strain])
        x = np.ascontiguousarray((self.anchor+self.project(u,periodic))*affine)
        energy, work, grad = np.zeros(3), np.zeros(3), np.empty_like(x)
        self.fn(len(x),x,self.width*affine[0],self.depth*affine[2],periodic,
                self.law["support"],self.law["cutoff"],self.law["deadzone"],scale,
                self.normalization,self.q0,self.law["model"]=="pair",
                200000*.0004/.072,50000*.0004/.072,energy,work,grad)
        return energy, work, self.project(grad*affine,periodic).ravel()

    def relax(self, u, strain, scale, periodic):
        def objective(v):
            e, _, grad = self.evaluate(v,strain,scale,periodic)
            return e.sum(), grad
        result = minimize(objective,u.ravel(),jac=True,method="L-BFGS-B",
                          options=dict(gtol=2e-7,ftol=2e-15,maxiter=1600,maxls=50,maxcor=15))
        e, w, g = self.evaluate(result.x,strain,scale,periodic)
        return result.x, e, w, float(np.max(abs(g))), int(result.nit)


def calibrate(name):
    cell = FlatCell(LAWS[name])
    double_area = 2*cell.width**2
    states, records = {}, []
    def evaluate(scale):
        if scale not in states:
            nearest = min(states,key=lambda c:abs(c-scale)) if states else None
            results = []
            for periodic in (False, True):
                guess = cell.initial if nearest is None else states[nearest][int(periodic)][0]
                results.append(cell.relax(guess,0.,scale,periodic))
            states[scale] = results
            free, bulk = results
            tau = (free[2]-bulk[2]).sum()/double_area
            records.append(dict(cA=scale,ratio=tau,slab_grad=free[3],bulk_grad=bulk[3]))
            print(name, 'cA',scale,'tension/gamma',tau,'stationarity',free[3],bulk[3],flush=True)
        free, bulk = states[scale]
        return (free[2]-bulk[2]).sum()/double_area-1
    guess = 70. if LAWS[name]["model"]=="pair" else 4.
    v = evaluate(guess)
    a = guess
    for _ in range(9):
        b = a*(2 if v<0 else .5)
        fb = evaluate(b)
        if fb*v<=0:
            root = brentq(evaluate,min(a,b),max(a,b),xtol=2e-5)
            break
        a, v = b, fb
    else:
        raise RuntimeError(f"No positive calibration bracket for {name}: {records}")
    evaluate(root)
    free, bulk = states[root]
    envelope = (free[2]-bulk[2])/double_area
    fd = []
    for step in (1e-4, 3e-5):
        values, gradients = [], []
        for strain in (-step,step):
            f = cell.relax(free[0],strain,root,False)
            b = cell.relax(bulk[0],strain,root,True)
            values.append((f[1].sum()-b[1].sum())/double_area)
            gradients.extend([f[3],b[3]])
        fd.append(dict(strain=step,ratio=(values[1]-values[0])/(2*step),
                       max_projected_gradient=max(gradients)))
    # An independent displacement FD checks the joint potential (including pressure
    # and repulsion) away from the minimum where its projected gradient is nonzero.
    rng = np.random.default_rng(12)
    v = cell.project(rng.normal(size=cell.anchor.shape)).ravel()
    v /= np.linalg.norm(v)
    point = free[0]+0.008*v
    _, _, grad = cell.evaluate(point,0.,root,False)
    delta = 2e-6
    up = cell.evaluate(point+delta*v,0.,root,False)[0].sum()
    down = cell.evaluate(point-delta*v,0.,root,False)[0].sum()
    data = dict(name=name,**LAWS[name],cA=root,tension_over_gamma=sum(envelope),
                contributions_over_gamma=envelope.tolist(),slab_projected_gradient=free[3],
                bulk_projected_gradient=bulk[3],finite_difference=fd,
                directional_gradient_error=abs((up-down)/(2*delta)-grad@v),
                trace=records,cell_width=cell.width,cell_depth=cell.depth,regular_gamma=.072)
    (OUT/f"{name}_calibration.json").write_text(json.dumps(data,indent=2),encoding="utf8")
    print('final',name,root,fd,flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate",choices=LAWS)
    calibrate(parser.parse_args().candidate)
