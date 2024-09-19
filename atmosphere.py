from structlog import get_logger
from fibonacci_spiral import Fibonacci


class Atmosphere():
    def __init__(self, num_pixels: int):
        self._setup_logging()
        self.construct(num_pixels)
        
    def _setup_logging(self):
        self.logger = get_logger()
        self.logger = self.logger.bind(src="atmosphere")
        
    def construct(self, num_pixels: int):
        self.logger.info("atmsophere constructed")
        
        fibonacci_sphere = Fibonacci(num_pixels)
        