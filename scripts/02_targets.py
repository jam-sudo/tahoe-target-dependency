import argparse

from dependency import build_variation
from panel import build_panel
from plates import plates


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    stages = {"plates": plates, "panel": build_panel, "variation": build_variation}
    parser.add_argument("stage", choices=stages)
    stages[parser.parse_args().stage]()
