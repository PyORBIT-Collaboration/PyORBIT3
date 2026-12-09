"""Track a proton bunch through a carbon foil using full scattering."""

import argparse

from orbit.core.bunch import Bunch
from orbit.core.foil import Foil
from orbit.core.orbit_utils import random as orbit_random


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--thickness",
        type=int,
        choices=(400, 400000),
        default=400000,
        help="Foil areal density in micrograms per square centimeter (default 400000).",
    )
    args = parser.parse_args()
    orbit_random.seed(0)

    bunch = Bunch()
    bunch.getSyncParticle().kinEnergy(1.0)  # GeV
    particle_count = 1000
    for index in range(particle_count):
        x = 0.04 * (2 * index / (particle_count - 1) - 1)
        bunch.addParticle(x, 0.0, 0.0, 0.0, 0.0, 0.0)
    bunch.addParticle(0.2, 0.0, 0.0, 0.0, 0.0, 0.0)  # Outside the foil.

    # The rectangular bounds are in meters.
    foil = Foil(-0.05, 0.05, -0.05, 0.05, args.thickness)
    lost_bunch = Bunch()
    foil.traverseFoilFullScatter(bunch, lost_bunch)

    print(f"Foil hits = {foil.getnHits()}")
    print(f"Surviving particles = {bunch.getSize()}")
    print(f"Lost particles = {lost_bunch.getSize()}")


if __name__ == "__main__":
    main()
