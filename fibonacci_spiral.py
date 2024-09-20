import math
import numpy as np
from structlog import get_logger
from scipy.spatial import SphericalVoronoi, geometric_slerp
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D

class Fibonacci():
    def __init__(self, samples: int):
        self._setup_logging()
        self.generate(samples)
        self.create_veronoi_pattern()
    
    def _setup_logging(self):
        self.logger = get_logger()
        self.logger = self.logger.bind(src="fibonacci")
    
    def generate(self, samples: int):
        self.points_cartesian = []
        self.points_polar = []
        phi = math.pi * (3. - math.sqrt(5.))  # golden angle in radians

        for i in range(samples):
            golden = phi * i  # golden angle increment

            y = 1 - (i / float(samples - 1)) * 2  # y goes from 1 to -1
            radius = math.sqrt(1 - y * y)  # radius at y
            x = math.cos(golden) * radius
            z = math.sin(golden) * radius

            theta = math.acos(z)
            varphi = np.arctan2(y, x)

            threshold = 0.0*np.pi
            if theta > threshold and theta < np.pi-threshold:
                self.points_cartesian.append([x, y, z])
                self.points_polar.append([varphi, theta])
            else:
                self.logger.warn("point not included with theta {theta:.2g}, varphi {varphi:.2g}")
                
        self.points_cartesian = np.array(self.points_cartesian)
        self.points_polar = np.array(self.points_polar)
        self.logger.debug("generated fibonacci sphere")

    def get_points_cartesian(self):
        return self.points_cartesian
    
    def get_points_polar(self):
        return self.points_polar
    
    def create_veronoi_pattern(self):
        self.veronoi = SphericalVoronoi(self.get_points_cartesian(), radius=1, threshold=1e-6)
        self.veronoi.sort_vertices_of_regions()
        self.logger.debug("created and sorted veronoi pattern")
        
    def calculate_veronoi_areas(self) -> np.ndarray:
        return self.veronoi.calculate_areas()
    
    def get_veronoi_regions(self) -> np.ndarray:
        return np.array(self.veronoi.regions())

    def plot(self):
        points = self.get_points_cartesian()
        fig = plt.figure(num="sphere", figsize=(7,7))
        ax = fig.add_subplot(111, projection='3d')

        # Unpack the points
        xs = points[:, 0]
        ys = points[:, 1]
        zs = points[:, 2]

        # Create scatter plot
        ax.scatter(xs, ys, zs, c='blue', s=25, marker='o')
        
        if self.veronoi is not None:
            ax.scatter(self.veronoi.vertices[:, 0], self.veronoi.vertices[:, 1], self.veronoi.vertices[:, 2], s=10, c='g')
            # indicate Voronoi regions (as Euclidean polygons)
            t_vals = np.linspace(0, 1, 2000)
            for region in self.veronoi.regions:
                n = len(region)
                for i in range(n):
                    start = self.veronoi.vertices[region][i]
                    end = self.veronoi.vertices[region][(i + 1) % n]
                    result = geometric_slerp(start, end, t_vals)
                    ax.plot(result[..., 0],
                            result[..., 1],
                            result[..., 2],
                            c='k',
                            linewidth=0.3,
                            )

        # Set labels
        ax.set_xlabel('X axis')
        ax.set_ylabel('Y axis')
        ax.set_zlabel('Z axis')

        # Set plot title
        ax.set_title(f'3D Scatter Plot of Fibonacci Sphere with {len(xs)} samples')

        plt.show()
