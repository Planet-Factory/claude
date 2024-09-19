from structlog import get_logger

class Atmosphere():
    def __init__(self):
        self._setup_logging()
        self.construct()
        
    def _setup_logging(self):
        self.logger = get_logger()
        self.logger = self.logger.bind(src="atmosphere")
        
    def construct(self):
        self.logger.info("atmsophere constructed")