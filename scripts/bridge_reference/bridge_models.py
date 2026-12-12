"""Isolated pendular bridges between equal, rigid spheres in zero gravity.

Lengths scale with R, liquid volume with R**3, positive attraction with
2*pi*R*gamma and free energy with gamma*R**2. Angles are in radians.
No model in this module infers a bridge volume from a coating.
"""
from dataclasses import dataclass
from math import asin, cos, isfinite, log, pi, radians, sin, sqrt

import numpy as np
from scipy.optimize import brentq, minimize_scalar


def _check(volume, theta):
    # Conservative common test range for all three methods.
    if not 1e-6 <= volume < .1 or not 0 <= theta <= radians(40):
        raise ValueError("Require 1e-6 <= V/R^3 < 0.1 and 0 <= theta <= 40 degrees")


def rupture(volume, theta):
    """Willett gap D/R, also used in Bagheri et al. (arXiv:2310.11485, Eq. 17)."""
    _check(volume, theta)
    v = volume**(1/3)
    return (1 + theta/2)*(v + .1*v*v)


def fitted_forces(volume, theta, gap):
    """Return Willett reduced and Bagheri forces on the intact branch."""
    limit = rupture(volume, theta)
    if not 0 <= gap <= limit:
        raise ValueError("Fit requires a nonnegative gap up to its rupture limit")
    # Gladkyy & Schwarze, arXiv:1403.7926, Eqs. 6, 8. The argument is HALF the gap.
    half = gap/(2*sqrt(volume))
    willett = cos(theta)/(1 + 2.1*half + 10*half**2)
    # Bagheri, Roy & Pöschel, arXiv:2310.11485, Eqs. 18, 24-30.
    v, s = volume, gap/limit
    a = .4158*v**.2835 + .6474
    b = -.2087*v**.3113 + 2.267
    f0 = (1 - .3823*v**.2586)*(1 - a*sin(theta**b))
    a_s = -.3319*v**.4974 + .6717*v**.1995
    b_s = 13.84*v**(-.3909) - 12.11*v**(-.3945)
    a_c = -.007815*log(v)**2 - .2105*log(v) - 1.426
    b_c = -1.78*v**.8351 + .6669*v**(-.0139)
    c = 1 + a_c*theta**3 + b_c*theta
    bagheri = f0*(1 + a_s*s)/(1 + c*b_s*s*(a_s+s))
    return willett, bagheri


@dataclass(frozen=True)
class State:
    gap: float
    volume: float
    neck: float
    contact: float
    force: float
    pressure: float
    energy: float


class YoungLaplace:
    """Symmetric meridian with a single neck, continued from contact to its fold.

    At fixed neck radius n solve the volume constraint for the contact radius b.
    Maximizing separation along this family avoids using a fitted rupture law.
    For a prescribed gap use the larger-neck solution connected to D=0.
    """
    def __init__(self, volume, theta, order=48):
        _check(volume, theta)
        self.volume, self.theta = volume, theta
        nodes, weights = np.polynomial.legendre.leggauss(order)
        self.t2, self.weights = ((nodes+1)/2)**2, weights/2
        # Bracket the contact branch in the supported volume and angle range.
        lower, upper = .07*volume**(1/3), 1.25*volume**.25
        result = minimize_scalar(lambda n: -self.at_neck(n).gap, method="bounded",
                                 bounds=(lower, upper), options={"xatol": 1e-12})
        if not result.success or not lower < .999*result.x < 1.001*result.x < upper:
            raise ValueError("Unable to bracket the Young-Laplace fold")
        self.fold = self.at_neck(result.x)
        self.touch = self.at_neck(brentq(lambda n: self.at_neck(n).gap, result.x, upper, xtol=1e-14))

    def profile(self, neck, contact):
        """First integral q=dz/ds=(A+B*r^2)/r, s is meridional arc length.

        A is the axial tension and 2B the inner minus outer pressure in reduced
        units. Substituting r=n+(b-n)t^2 cancels the square root at the neck.
        """
        n, b = neck, contact
        if not 0 < n < b < cos(self.theta):
            raise ValueError("Expected a monotone meridian up to the contact line")
        B = (b*sin(self.theta+asin(b))-n)/((b-n)*(b+n))
        r = n + (b-n)*self.t2
        q = (n + B*(b-n)*self.t2*(r+n))/r
        ds = self.weights*2*np.sqrt((b-n)*r/((1-B*(r+n))*(1+q)))
        dz = ds*q
        h = b*b/(1+sqrt(1-b*b))
        # Subtract the two spherical caps from volume. Wetting energy uses
        # Young's condition at both contact lines, relative to dry spheres.
        gap = 2*(dz.sum()-h)
        volume = 2*pi*((r*r)@dz-h*h*(1-h/3))
        energy = 4*pi*(r@ds-cos(self.theta)*h)
        return State(float(gap), float(volume), n, b, n-B*n*n, 2*B, float(energy))

    def at_neck(self, neck):
        contact = brentq(lambda b: self.profile(neck, b).volume-self.volume,
                         neck+1e-12, .98*cos(self.theta), xtol=1e-14)
        return self.profile(neck, contact)

    def at_gap(self, gap):
        if not isfinite(gap) or not 0 <= gap <= self.fold.gap:
            raise ValueError("Gap outside the Young-Laplace branch")
        if gap == 0:
            return self.touch
        if gap == self.fold.gap:
            return self.fold
        n = brentq(lambda n: self.at_neck(n).gap-gap, self.fold.neck, self.touch.neck, xtol=1e-14)
        return self.at_neck(n)
