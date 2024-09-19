from math import pi

from structlog import get_logger

from claude_constants import DAY, DT

class Sun():
    def __init__(self):
        self.logger = get_logger()
        self.logger = self.logger.bind(src = "sun")
        self.longitude = 0
        self.dt = DT

    def calculate_next_longitude(self):
        new_longitude = self.longitude + self.dt * 2 * pi / DAY
        self.logger.bind(prev_lon=f'{self.longitude:.2g}').debug(f'new sun longitude is {new_longitude:.2g}')
        self.longitude = new_longitude

