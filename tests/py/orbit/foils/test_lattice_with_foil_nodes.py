from orbit.core.bunch import Bunch
from orbit.foils import TeapotFoilNode, addTeapotFoilNode
from orbit.teapot import DriftTEAPOT, TEAPOT_Lattice


def test_lattice_foil_simple_scattering_preserves_particles():
    lattice = TEAPOT_Lattice()
    lattice.addNode(DriftTEAPOT(length=2.0))

    foil = TeapotFoilNode(-0.1, 0.1, -0.1, 0.1, 400)
    foil.setScatterChoice(1)  # Simple scattering
    addTeapotFoilNode(lattice, 1.0, foil)

    assert lattice.getLength() == 2.0
    assert lattice.getNodePositionsDict()[foil] == (1.0, 1.0)

    bunch = Bunch()
    bunch.getSyncParticle().kinEnergy(1.0)
    bunch.addParticle(0.0, 0.0, 0.0, 0.0, 0.0, 0.0)  # Hits the foil.
    bunch.addParticle(0.2, 0.0, 0.0, 0.0, 0.0, 0.0)  # Misses the foil.
    lost_bunch = Bunch()

    lattice.trackBunch(bunch, {"lostbunch": lost_bunch})

    assert foil.getnHits() == 1
    assert bunch.getSize() == 2
    assert lost_bunch.getSize() == 0


def test_count_only_foil_accumulates_hits_across_passes():
    foil = TeapotFoilNode(-0.1, 0.1, -0.1, 0.1, 400)
    foil.setScatterChoice(2)  # Count only

    bunch = Bunch()
    bunch.getSyncParticle().kinEnergy(1.0)
    bunch.addParticle(0.0, 0.0, 0.0, 0.0, 0.0, 0.0)  # Inside.
    bunch.addParticle(0.1, 0.0, -0.1, 0.0, 0.0, 0.0)  # On the boundary.
    bunch.addParticle(0.2, 0.0, 0.0, 0.0, 0.0, 0.0)  # Outside in x.
    bunch.addParticle(0.0, 0.0, 0.2, 0.0, 0.0, 0.0)  # Outside in y.
    params = {"bunch": bunch}

    assert foil.getnHits() == 0
    foil.track(params)
    assert foil.getnHits() == 2
    assert foil.getnHits() == 2  # Reading the counter does not reset it.

    foil.track(params)
    assert foil.getnHits() == 4
    assert bunch.getSize() == 4
