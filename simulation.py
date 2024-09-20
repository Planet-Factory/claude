import time
import datetime
from structlog import get_logger

from claude_constants import DAY, DT
from sun import Sun
from atmosphere import Atmosphere

class Simulation():
    def __init__(self):
        self.logger = get_logger()
        self.logger = self.logger.bind(src="simulation engine")
        
        self.is_running = False
        self._time = 0
        self._dt = DT
        self._iteration = 0
        self.logger.info("initialised simulation engine")
    
    def iterate(self):
        self._time += DT
        self._iteration += 1
        
    def parse_sim_time(self) -> str:
        return str(datetime.timedelta(seconds=self._time))
    
    def run(self):
        if self.is_running:
            return
        
        self.is_running = True
        
        while self.is_running:
            iteration_start = time.time()
            self.simulate()
            self.iterate()
            self.logger.debug(f'iteration took {time.time()-iteration_start:.3g} seconds')
            
    def pause(self):
        if not self.is_running:
            return
        
        self.is_running = False

    def simulate(self):
        """
        This is the method that models should override to calculate a single
        time-step of the simulation.
        """
        pass

class ClimateModel(Simulation):
    def __init__(self, num_points: int):
        super().__init__()
        
        # Setup
        self._setup_logging()
        self._setup_model(num_points)
        
        self.logger.info("initialised climate model")
        
    def _setup_logging(self):
        self.logger = self.logger.bind(src="climate model")
    
    def _setup_model(self, num_points: int):
        # Setup Sun
        self.sun = Sun()
        # Build atmosphere
        self.atmsophere = Atmosphere(num_pixels=num_points)
    
    def simulate(self):
        self.logger.bind(iter=self._iteration, sim_time=self.parse_sim_time()).debug("running simulation")
        
        time.sleep(5)
        
        # At end of iteration calculate the next longitude
        self.sun.calculate_next_longitude()
        

    
        
    
    