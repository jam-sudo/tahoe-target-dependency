import argparse

from panel import build_panel
from plates import plates


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=["plates", "panel"])
    if parser.parse_args().stage == "plates":
        plates()
    else:
        build_panel()
