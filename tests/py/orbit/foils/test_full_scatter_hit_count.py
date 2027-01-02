"""Regression checks for hit counting across full-scattering material steps."""

import pytest

from orbit.core.bunch import Bunch
from orbit.core.foil import Foil
from orbit.core.orbit_utils import random as orbit_random


@pytest.mark.parametrize(
    "scatter, thickness",
    [("counter", 400000), ("full", 400), ("full", 400000)],
    ids=["counter-control", "full-400", "full-400000"],
)
def test_one_hit_per_particle_per_traversal(scatter, thickness):
    orbit_random.seed(0)
    bunch = Bunch()
    bunch.mass(0.93827231)
    bunch.getSyncParticle().kinEnergy(1.0)

    # Each of these particles enters the foil exactly once in this call.
    entering = 1000
    for _ in range(entering):
        bunch.addParticle(0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    # A particle missing the foil must not contribute a hit.
    bunch.addParticle(0.2, 0.0, 0.0, 0.0, 0.0, 0.0)

    lost = Bunch()
    lost.addPartAttr("LostParticleAttributes")
    foil = Foil(-0.05, 0.05, -0.05, 0.05, thickness)
    assert foil.getnHits() == 0

    if scatter == "full":
        foil.traverseFoilFullScatter(bunch, lost)
    else:
        foil.traverseFoilCounter(bunch)

    # Absorbed particles also entered once; losses do not change the expectation.
    assert bunch.getSize() + lost.getSize() == entering + 1
    assert foil.getnHits() == entering
