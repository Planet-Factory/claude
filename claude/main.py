from claude_constants import DAY
from claude_plotting import plotting_init
from construct_atmosphere import build_atmosphere
from simulation import run

from claude.__version__ import __version__


def main():
    print(__version__)
    # initialise atmosphere, create points at initial temperatures
    atmosphere = build_atmosphere(150)

    # visualise_pixels(atmosphere)
    # polar_diagnostic_plotting(atmosphere)
    fig = plotting_init(atmosphere)

    sun_lon = 0  # where the sun is initially overhead
    time = 0  # start the clock

    while True:
        # output how far we are into the simulation
        print("TIME: ", str(round(time / DAY, 2)).zfill(2), "days")

        # perform calculations, move onto the next time step
        sun_lon, time = run(sun_lon, time, atmosphere, fig)
