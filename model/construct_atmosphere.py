'''Kept so that existing scripts (e.g. "import construct_atmosphere as cs";
cs.build_atmosphere(...)) still work. The model is now split into:

    grid.py             the Atmosphere, Pixel and Boundary classes, and build_atmosphere()
    thermodynamics.py   radiation, adiabatic heating/cooling, surface heat flux
    dynamics.py         geopotential, vertical velocity, surface pressure, winds
    advection.py        horizontal and vertical advection
    convection.py       dry convective adjustment
'''
from grid import (Atmosphere, Boundary, Fields, Pixel, add_extra_points,
                  build_atmosphere, vertical_grid)

__all__ = ['Atmosphere', 'Boundary', 'Fields', 'Pixel', 'add_extra_points',
           'build_atmosphere', 'vertical_grid']
