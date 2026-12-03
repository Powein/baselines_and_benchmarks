"""Downstream extension for testing return of the opposed-jet sheet beyond the base camera."""
from sphbench.jeske_cases import water_bell


def build_case(resolution):
    return water_bell(__file__, resolution, duration=.24, lower_y=-.14)
