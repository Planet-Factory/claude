from structlog import get_logger
import numpy as np

from fibonacci_spiral import Fibonacci
from claude_constants import PLANETARY_RADIUS

class Atmosphere():
    def __init__(self, num_pixels: int):
        self._setup_logging()
        self.construct(num_pixels)
        
    def _setup_logging(self):
        self.logger = get_logger()
        self.logger = self.logger.bind(src="atmosphere")
        
    def construct(self, num_pixels: int):
        self.logger.info("constructing atmosphere...")
        
        self.sphere = Fibonacci(num_pixels)
        self.latitudes = np.array([point[0] for point in self.sphere.get_points_polar()])
        self.latitudes = np.array([point[1] for point in self.sphere.get_points_polar()])
        
        self.pressure_levels = [
            i * 100 for i in [1000, 950, 900, 800, 700, 500, 250, 100, 50, 10, 1]
        ]
        
        self.pixel_areas = self.sphere.calculate_veronoi_areas() * (PLANETARY_RADIUS ** 2)

        temp_profile = self.calc_temp_profile_from_std_atmosphere()
        
    def calc_temp_profile_from_std_atmosphere(self) -> np.ndarray:
        f = open("standard_atmosphere.txt", "r")
        standard_temp = []
        standard_pressure = []
        for x in f:
            h, t, r, p = x.split()
            standard_temp.append(float(t))
            standard_pressure.append(float(p))
        f.close()
        
        return np.interp(
            x=self.pressure_levels[::-1],
            xp=standard_pressure[::-1],
            fp=standard_temp[::-1]
        )[::-1]
        
        