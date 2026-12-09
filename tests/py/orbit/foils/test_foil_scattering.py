from pathlib import Path

import pytest

from orbit.core.bunch import Bunch
from orbit.core.foil import Foil
from orbit.core.orbit_utils import random as orbit_random


INPUTS = Path(__file__).parent / "inputs"


def read_particle_rows(path):
    return [
        tuple(map(float, line.split()))
        for line in path.read_text().splitlines()
        if line.strip() and not line.startswith("%")
    ]


@pytest.mark.parametrize("thickness, lost_count", [(400, 0), (400000, 6)])
def test_full_scattering_matches_reference(thickness, lost_count, tmp_path):
    orbit_random.seed(0)
    bunch = Bunch()
    bunch.readBunch(str(INPUTS / "parts.dat"))
    bunch.getSyncParticle().kinEnergy(1.0)
    initial_count = bunch.getSize()
    lost_bunch = Bunch()
    lost_bunch.addPartAttr("LostParticleAttributes")
    foil = Foil(-0.05, 0.05, -0.05, 0.05, thickness)

    foil.traverseFoilFullScatter(bunch, lost_bunch)

    assert lost_bunch.getSize() == lost_count
    assert bunch.getSize() + lost_count == initial_count

    output_path = tmp_path / "scattered_bunch.dat"
    bunch.dumpBunch(str(output_path))
    expected_rows = read_particle_rows(INPUTS / f"scatteredbunch{thickness}.dat")
    for actual, expected in zip(read_particle_rows(output_path), expected_rows, strict=True):
        assert actual == pytest.approx(expected)

    if lost_count:
        output_path = tmp_path / "lost_bunch.dat"
        lost_bunch.dumpBunch(str(output_path))
        expected_lost_rows = read_particle_rows(INPUTS / "lostbunch400000.dat")
        for actual, expected in zip(read_particle_rows(output_path), expected_lost_rows, strict=True):
            assert actual == pytest.approx(expected)
