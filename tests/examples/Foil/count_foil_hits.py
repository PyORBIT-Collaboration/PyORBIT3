"""Use a TEAPOT foil node to count hits across multiple passes."""

from orbit.core.bunch import Bunch
from orbit.foils import TeapotFoilNode, addTeapotFoilNode
from orbit.teapot import DriftTEAPOT, TEAPOT_Lattice


def main():
    lattice = TEAPOT_Lattice()
    lattice.addNode(DriftTEAPOT(length=2.0))
    foil = TeapotFoilNode(-0.1, 0.1, -0.1, 0.1, 400)
    foil.setScatterChoice(2)  # Count hits without scattering.
    addTeapotFoilNode(lattice, 1.0, foil)

    bunch = Bunch()
    bunch.getSyncParticle().kinEnergy(1.0)  # GeV
    bunch.addParticle(0.0, 0.0, 0.0, 0.0, 0.0, 0.0)  # Inside the foil.
    bunch.addParticle(0.1, 0.0, -0.1, 0.0, 0.0, 0.0)  # On the foil boundary.
    bunch.addParticle(0.2, 0.0, 0.0, 0.0, 0.0, 0.0)  # Outside the foil.

    print(f"Initial foil hits = {foil.getnHits()}")
    for pass_number in (1, 2):
        lattice.trackBunch(bunch, {})
        print(f"Cumulative foil hits after pass {pass_number} = {foil.getnHits()}")


if __name__ == "__main__":
    main()
