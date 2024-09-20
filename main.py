from simulation import ClimateModel

import structlog 
import logging
import argparse

parser = argparse.ArgumentParser(prog="CLAuDE")
parser.add_argument('-d', '--debug', dest="debug", action="store_true")
args = parser.parse_args()

def configure_logging():
    if args.debug:
        structlog.configure(wrapper_class=structlog.make_filtering_bound_logger(logging.DEBUG))
    else:
        structlog.configure(wrapper_class=structlog.make_filtering_bound_logger(logging.INFO))

if __name__ == "__main__":
    configure_logging()
    
    claude = ClimateModel(num_points=1000)
    claude.run()


