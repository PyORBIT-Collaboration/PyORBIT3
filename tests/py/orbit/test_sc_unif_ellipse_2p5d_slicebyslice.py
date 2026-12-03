"""Tests of the 2.5D and slice-by-slice uniform-ellipse space charge solvers."""

import math
from pathlib import Path
import runpy

import pytest

np = pytest.importorskip("numpy")

from orbit.core.bunch import Bunch
from orbit.core.spacecharge import (
    SpaceChargeCalcUnifEllipse2DSliceBySlice,
    SpaceChargeCalcUnifEllipse2p5D,
)

SOLVERS = [SpaceChargeCalcUnifEllipse2p5D, SpaceChargeCalcUnifEllipse2DSliceBySlice]


def uniform_disk(a=0.01, b=0.006, angle=0.0, center=(0.0, 0.0), rings=16, spokes=32):
    r = np.sqrt((np.arange(rings) + 0.5) / rings)
    t = 2 * np.pi * np.arange(spokes) / spokes
    xy = np.column_stack(
        ((a * r[:, None] * np.cos(t)).ravel(), (b * r[:, None] * np.sin(t)).ravel())
    )
    c, s = math.cos(angle), math.sin(angle)
    return xy @ np.array([[c, s], [-s, c]]) + center


def make_bunch(particles, weights=None, energy=0.2):
    """particles: rows of (x, y, z). Weights default to 1e11 / N."""
    bunch = Bunch()
    bunch.getSyncParticle().kinEnergy(energy)
    bunch.macroSize(1.0e11 / len(particles))
    if weights is not None:
        bunch.addPartAttr("macrosize")
    for i, (x, y, z) in enumerate(particles):
        bunch.addParticle(x, 0.001, y, -0.002, z, 0.004)
        if weights is not None:
            bunch.partAttrValue("macrosize", i, 0, weights[i])
    return bunch


def tensor_bunch(xy, z, weights_z=None):
    """Every transverse point at every z, so all slices share one shape."""
    particles = [(x, y, zz) for zz in z for (x, y) in xy]
    weights = None
    if weights_z is not None:
        weights = [w for w in weights_z for _ in xy]
    return make_bunch(particles, weights)


def kick_factor(bunch, length):
    sync = bunch.getSyncParticle()
    return 2 * length * bunch.classicalRadius() / (sync.beta() ** 2 * sync.gamma() ** 3)


def slice_centers(calculator):
    z_min, z_max = calculator.getZLimits()
    dz = (z_max - z_min) / calculator.getNSlices()
    return z_min + (np.arange(calculator.getNSlices()) + 0.5) * dz, dz


@pytest.mark.parametrize("solver", SOLVERS)
@pytest.mark.parametrize("slices", [2, 7])
def test_line_density_conserves_charge(solver, slices):
    rng = np.random.default_rng(3)
    z = rng.normal(size=500) * 0.2 + 3.0
    weights = rng.uniform(0.5, 1.5, size=z.size) * 1e8
    xy = uniform_disk(rings=2, spokes=4)
    bunch = make_bunch(
        [(x, y, zz) for zz in z for (x, y) in xy], [w for w in weights for _ in xy]
    )
    calculator = solver(nEllipses=3, nSlices=slices)
    calculator.bunchAnalysis(bunch)
    assert calculator.getZLimits() == pytest.approx((z.min(), z.max()))
    centers, dz = slice_centers(calculator)
    total = len(xy) * weights.sum()
    density = [calculator.getLineDensity(zz) for zz in centers]
    assert sum(density) * dz == pytest.approx(total, rel=1e-12)
    # Outside the charged extent the density, and hence the field, vanish.
    for zz in [z.min() - 1e-9, z.max() + 1e-9]:
        assert calculator.getLineDensity(zz) == 0.0
        assert calculator.calculateField(0.001, 0.002, zz) == (0.0, 0.0)


def test_gaussian_line_density():
    # Quiet inverse-CDF sampling of a Gaussian current profile.
    from statistics import NormalDist

    sigma, count = 0.05, 4000
    z = np.array([sigma * NormalDist().inv_cdf((i + 0.5) / count) for i in range(count)])
    bunch = tensor_bunch(uniform_disk(rings=2, spokes=4), z)
    calculator = SpaceChargeCalcUnifEllipse2p5D(nSlices=64)
    calculator.bunchAnalysis(bunch)
    for zz in [-sigma, -0.3 * sigma, 0.0, 0.5 * sigma, 1.5 * sigma]:
        expected = 1e11 / (math.sqrt(2 * math.pi) * sigma) * math.exp(-0.5 * (zz / sigma) ** 2)
        assert calculator.getLineDensity(zz) == pytest.approx(expected, rel=0.01)


@pytest.mark.parametrize("ellipses", [1, 5])
def test_2p5d_is_one_shape_times_line_density(ellipses):
    xy = uniform_disk(angle=0.4, center=(0.02, -0.01))
    rng = np.random.default_rng(1)
    z = rng.uniform(-0.5, 1.0, size=40)
    weights = rng.uniform(0.2, 1.0, size=z.size)
    bunch = tensor_bunch(xy, z, weights)
    one_bin = SpaceChargeCalcUnifEllipse2p5D(ellipses)
    one_bin.bunchAnalysis(bunch)
    calculator = SpaceChargeCalcUnifEllipse2p5D(ellipses, 8)
    calculator.bunchAnalysis(bunch)
    # The transverse fit does not depend on the longitudinal binning.
    assert calculator.getCenter() == one_bin.getCenter()
    assert calculator.getAngle() == one_bin.getAngle()
    for i in range(ellipses):
        assert calculator.getEllipseParameters(i) == one_bin.getEllipseParameters(i)
    for x, y, zz in [(0.021, -0.012, 0.1), (0.05, 0.02, -0.4), (0.0, 0.0, 0.93)]:
        expected = np.array(one_bin.calculateField(x, y, zz)) / one_bin.getLineDensity(zz)
        expected *= calculator.getLineDensity(zz)
        np.testing.assert_allclose(calculator.calculateField(x, y, zz), expected, rtol=1e-12)

    # The kick is the normalized field times the usual perveance factor.
    length = 0.2
    factor = kick_factor(bunch, length)
    fields = [calculator.calculateField(bunch.x(i), bunch.y(i), bunch.z(i)) for i in range(bunch.getSize())]
    calculator.trackBunch(bunch, length)
    kicks = [(bunch.xp(i) - 0.001, bunch.yp(i) + 0.002) for i in range(bunch.getSize())]
    np.testing.assert_allclose(kicks, factor * np.array(fields), rtol=1e-11, atol=1e-18)
    assert bunch.z(0) == z[0] and bunch.dE(0) == 0.004


def test_slices_fit_independent_ellipses():
    # With three slices over [0, 3], particles at z = 0, 1.5 and 3 lie at or
    # beyond the slice centers, so each group charges exactly one slice.
    shapes = [
        dict(a=0.010, b=0.004, angle=0.3, center=(0.001, 0.002)),
        dict(a=0.006, b=0.005, angle=-1.0, center=(-0.003, 0.0)),
        dict(a=0.002, b=0.008, angle=0.0, center=(0.0, 0.004)),
    ]
    z_groups = [0.0, 1.5, 3.0]
    intensities = [1e11, 3e11, 2e11]
    particles, weights = [], []
    for shape, zz, intensity in zip(shapes, z_groups, intensities):
        xy = uniform_disk(**shape)
        particles += [(x, y, zz) for (x, y) in xy]
        weights += [intensity / len(xy)] * len(xy)
    bunch = make_bunch(particles, weights)
    calculator = SpaceChargeCalcUnifEllipse2DSliceBySlice(1, 3)
    calculator.bunchAnalysis(bunch)
    np.testing.assert_allclose([calculator.getSliceZ(k) for k in range(3)], [0.5, 1.5, 2.5])
    # The rms-equivalent semi-axes of the discrete uniform disk.
    r2 = np.mean((np.arange(16) + 0.5) / 16)
    scale = math.sqrt(4 * r2 / 2)
    for k, (shape, intensity) in enumerate(zip(shapes, intensities)):
        a, b, q = calculator.getEllipseParameters(k, 0)
        major, minor = max(shape["a"], shape["b"]), min(shape["a"], shape["b"])
        assert (a, b) == pytest.approx((major * scale, minor * scale), rel=1e-12)
        assert q == pytest.approx(intensity / 1.0, rel=1e-12)  # dz = 1
        assert calculator.getCenter(k) == pytest.approx(shape["center"], abs=1e-15)
        angle = shape["angle"] + (math.pi / 2 if shape["b"] > shape["a"] else 0)
        # Axes are undirected: compare angles modulo pi.
        assert math.cos(2 * (calculator.getAngle(k) - angle)) == pytest.approx(1, abs=1e-12)

    # Interior field of each slice is the analytic uniform-ellipse field.
    for k, (shape, zz) in enumerate(zip(shapes, z_groups)):
        a, b, q = calculator.getEllipseParameters(k, 0)
        c, s = math.cos(calculator.getAngle(k)), math.sin(calculator.getAngle(k))
        point = np.array(shape["center"]) + (0.0005, -0.0003)
        dx, dy = point - shape["center"]
        u, v = c * dx + s * dy, -s * dx + c * dy
        eu, ev = 2 * q * u / (a * (a + b)), 2 * q * v / (b * (a + b))
        np.testing.assert_allclose(
            calculator.calculateField(*point, zz), (c * eu - s * ev, s * eu + c * ev), rtol=1e-12
        )
    # Between slice centers the field is the linear blend of the two slices.
    point = (0.0004, 0.001)
    left = np.array(calculator.calculateField(*point, 0.5))
    right = np.array(calculator.calculateField(*point, 1.5))
    np.testing.assert_allclose(
        calculator.calculateField(*point, 0.75), 0.75 * left + 0.25 * right, rtol=1e-12
    )


@pytest.mark.parametrize("ellipses", [1, 6])
def test_slice_by_slice_reduces_to_2p5d_for_uncorrelated_beam(ellipses):
    xy = uniform_disk(angle=-0.6, center=(0.004, 0.001))
    rng = np.random.default_rng(7)
    z = rng.normal(size=60) * 0.1
    bunch = tensor_bunch(xy, z, rng.uniform(0.5, 1.5, size=z.size))
    sliced = SpaceChargeCalcUnifEllipse2DSliceBySlice(ellipses, 10)
    projected = SpaceChargeCalcUnifEllipse2p5D(ellipses, 10)
    sliced.bunchAnalysis(bunch)
    projected.bunchAnalysis(bunch)
    for x, y, zz in [(0.0045, 0.0012, 0.0), (0.01, -0.003, 0.07), (0.05, 0.05, -0.12)]:
        assert sliced.getLineDensity(zz) == pytest.approx(projected.getLineDensity(zz), rel=1e-12)
        # Fields are ~1e6 or more; atol covers rounding where they cancel.
        np.testing.assert_allclose(
            sliced.calculateField(x, y, zz), projected.calculateField(x, y, zz),
            rtol=1e-9, atol=1e-3,
        )


@pytest.mark.parametrize("solver", SOLVERS)
def test_one_bin_uses_rms_equivalent_length_everywhere(solver):
    # Gaussian current: the rms-equivalent length sqrt(12)*rms(z) is far
    # shorter than the extent between the extrema.
    from statistics import NormalDist

    count, sigma = 2000, 0.05
    z = np.array([sigma * NormalDist().inv_cdf((i + 0.5) / count) for i in range(count)])
    bunch = tensor_bunch(uniform_disk(rings=2, spokes=4), z)
    calculator = solver(2, 1)
    calculator.bunchAnalysis(bunch)
    expected = 1e11 / (math.sqrt(12) * z.std())
    for zz in (0.0, z.max(), 10 * z.max()):
        assert calculator.getLineDensity(zz) == pytest.approx(expected, rel=1e-12)
        assert calculator.calculateField(0.003, 0.001, zz) == calculator.calculateField(0.003, 0.001, 0.0)


def test_one_slice_matches_2p5d_with_one_bin():
    xy = uniform_disk()
    bunch = make_bunch([(x, y, 0.3 * x / 0.01 + 0.1 * (i % 3)) for i, (x, y) in enumerate(xy)])
    sliced = SpaceChargeCalcUnifEllipse2DSliceBySlice(4, 1)
    projected = SpaceChargeCalcUnifEllipse2p5D(4, 1)
    sliced.bunchAnalysis(bunch)
    projected.bunchAnalysis(bunch)
    z_min, z_max = sliced.getZLimits()
    for zz in np.linspace(z_min, z_max, 5):
        np.testing.assert_allclose(
            sliced.calculateField(0.004, 0.003, zz), projected.calculateField(0.004, 0.003, zz),
            rtol=1e-12,
        )


def test_slice_by_slice_tracks_z_correlated_size():
    # The horizontal size grows linearly with z. The 2.5D model sees only the
    # projected size, whereas each slice sees its own. Groups sit at the slice
    # centers, or at the ends, which belong wholly to the end slices.
    n = 11
    dz = 2.0 / n
    z_groups = [-1.0] + [-1 + (k + 0.5) * dz for k in range(1, n - 1)] + [1.0]
    xy = uniform_disk()
    bunch = make_bunch([(x * (1 + 0.5 * zz), y, zz) for zz in z_groups for (x, y) in xy])
    sliced = SpaceChargeCalcUnifEllipse2DSliceBySlice(1, n)
    sliced.bunchAnalysis(bunch)
    for k, zz in enumerate(z_groups):
        a, b, q = sliced.getEllipseParameters(k, 0)
        # The discrete disk has exactly the rms moments of a uniform ellipse.
        axes = sorted([0.01 * (1 + 0.5 * zz), 0.006], reverse=True)
        assert (a, b) == pytest.approx(axes, rel=1e-12)
        assert q == pytest.approx(1e11 / n / dz, rel=1e-12)
    projected = SpaceChargeCalcUnifEllipse2p5D(1, n)
    projected.bunchAnalysis(bunch)
    head = sliced.calculateField(0.003, 0.0, 0.9)[0]
    tail = sliced.calculateField(0.003, 0.0, -0.9)[0]
    assert tail > 3 * head
    assert projected.calculateField(0.003, 0.0, -0.9)[0] == pytest.approx(
        projected.calculateField(0.003, 0.0, 0.9)[0], rel=1e-12
    )


def test_sparse_and_empty_slices():
    # Two clusters at the ends leave slices 1-3 and 6-8 empty. A single
    # particle midway between the centers of slices 4 and 5 is shared by them;
    # their covariances are singular, so they use the bunch covariance.
    xy = uniform_disk()
    particles = [(x, y, 0.0) for (x, y) in xy] + [(x, y, 1.0) for (x, y) in xy]
    particles.append((0.002, -0.001, 0.5))
    bunch = make_bunch(particles)
    weight = bunch.macroSize()
    calculator = SpaceChargeCalcUnifEllipse2DSliceBySlice(3, 10)
    calculator.bunchAnalysis(bunch)
    for k in (1, 2, 3, 6, 7, 8):
        assert calculator.getCenter(k) == (0.0, 0.0)
        assert all(calculator.getEllipseParameters(k, i)[2] == 0 for i in range(3))
    for k in (4, 5):
        assert calculator.getCenter(k) == pytest.approx((0.002, -0.001))
        shells = [calculator.getEllipseParameters(k, i) for i in range(3)]
        assert sum(q for _, _, q in shells) == pytest.approx(0.5 * weight / 0.1)
        assert all(a > 0 and b > 0 for a, b, _ in shells)
    for zz in (0.25, 0.75):
        assert calculator.getLineDensity(zz) == 0.0
        assert calculator.calculateField(0.001, 0.001, zz) == (0.0, 0.0)
    calculator.trackBunch(bunch, 0.1)
    assert all(
        math.isfinite(bunch.xp(i)) and math.isfinite(bunch.yp(i)) for i in range(bunch.getSize())
    )


@pytest.mark.parametrize("solver", SOLVERS)
def test_zero_weight_probes_do_not_change_the_fit(solver):
    xy = uniform_disk()
    z = np.linspace(-0.1, 0.1, 5)
    plain = tensor_bunch(xy, z)
    weighted = tensor_bunch(xy, z, [plain.macroSize()] * len(z))
    for probe in [(0.3, -0.2, 0.0), (0.0, 0.0, 5.0), (0.001, 0.0, -0.1)]:
        j = weighted.addParticle(probe[0], 0, probe[1], 0, probe[2], 0)
        weighted.partAttrValue("macrosize", j, 0, 0.0)
    left, right = solver(4, 4), solver(4, 4)
    left.bunchAnalysis(plain)
    right.bunchAnalysis(weighted)
    assert left.getZLimits() == right.getZLimits()
    for p in [(0.002, 0.001, 0.0), (0.03, 0.02, 0.06)]:
        np.testing.assert_allclose(left.calculateField(*p), right.calculateField(*p), rtol=1e-12)
    # The probe beyond the charged extent receives no kick.
    right.trackBunch(weighted, 0.1)
    far = weighted.getSize() - 2
    assert (weighted.xp(far), weighted.yp(far)) == (0.0, 0.0)


@pytest.mark.parametrize("solver", SOLVERS)
def test_clear_on_empty_zero_charge_and_deleted_particles(solver):
    calculator = solver(2, 4)
    bunch = tensor_bunch(uniform_disk(), [0.0, 1.0])
    calculator.bunchAnalysis(bunch)
    bunch.macroSize(0.0)
    calculator.bunchAnalysis(bunch)
    assert calculator.calculateField(0.001, 0.002, 0.5) == (0.0, 0.0)
    assert calculator.getLineDensity(0.5) == 0.0
    bunch.macroSize(1.0)
    bunch.deleteAllParticles()
    calculator.trackBunch(bunch, 0.1)
    assert calculator.calculateField(0.001, 0.002, 0.5) == (0.0, 0.0)


@pytest.mark.parametrize("solver", SOLVERS)
def test_invalid_inputs(solver):
    for args in [(0, 4), (-1, 4), (1, 0), (1, -3)]:
        with pytest.raises(ValueError):
            solver(*args)
    calculator = solver(2, 4)
    assert (calculator.getNEllipses(), calculator.getNSlices()) == (2, 4)
    defaults = (1, 1) if solver is SpaceChargeCalcUnifEllipse2p5D else (1, 32)
    assert (solver().getNEllipses(), solver().getNSlices()) == defaults
    with pytest.raises(ValueError):  # zero longitudinal extent
        calculator.bunchAnalysis(tensor_bunch(uniform_disk(), [0.2]))
    for z in [float("nan"), float("inf")]:
        with pytest.raises(ValueError):
            calculator.bunchAnalysis(tensor_bunch(uniform_disk(), [0.0, z]))
    with pytest.raises(TypeError):
        calculator.trackBunch(None, 0.1)
    with pytest.raises(ValueError):
        calculator.calculateField(0.0, 0.0, float("nan"))
    bunch = tensor_bunch(uniform_disk(), [0.0, 1.0])
    bunch.macroSize(-1)
    with pytest.raises(ValueError):
        calculator.bunchAnalysis(bunch)


def test_invalid_indices():
    calculator = SpaceChargeCalcUnifEllipse2p5D(2, 4)
    for i in (-1, 2):
        with pytest.raises(IndexError):
            calculator.getEllipseParameters(i)
    calculator = SpaceChargeCalcUnifEllipse2DSliceBySlice(2, 4)
    for slice_index, i in [(-1, 0), (4, 0), (0, -1), (0, 2)]:
        with pytest.raises(IndexError):
            calculator.getEllipseParameters(slice_index, i)
    for slice_index in (-1, 4):
        for method in (calculator.getCenter, calculator.getAngle, calculator.getSliceZ):
            with pytest.raises(IndexError):
                method(slice_index)


def test_singular_bunch_covariance_raises():
    # All charged particles on a line: no transverse ellipse exists.
    line = [(0.0, y, z) for y in (-1e-3, 0.0, 1e-3) for z in (0.0, 1.0)]
    for calculator in [s(1, 2) for s in SOLVERS]:
        with pytest.raises(ValueError):
            calculator.bunchAnalysis(make_bunch(line))


def test_lattice_insertion():
    from orbit.teapot import TEAPOT_Lattice, DriftTEAPOT
    from orbit.space_charge.sc2p5d import setSC2p5DAccNodes
    from orbit.space_charge.sc2dslicebyslice import setSC2DSliceBySliceAccNodes

    for solver, insert in [
        (SpaceChargeCalcUnifEllipse2p5D, setSC2p5DAccNodes),
        (SpaceChargeCalcUnifEllipse2DSliceBySlice, setSC2DSliceBySliceAccNodes),
    ]:
        lattice = TEAPOT_Lattice()
        drift = DriftTEAPOT("drift")
        drift.setLength(0.2)
        drift.setnParts(4)
        lattice.addNode(drift)
        lattice.initialize()
        nodes = insert(lattice, 0.04, solver(2, 4))
        assert sum(node.getLengthOfSC() for node in nodes) == pytest.approx(0.2)
        bunch = tensor_bunch(uniform_disk(), [0.0, 0.5, 1.0])
        before = bunch.xp(1)
        nodes[0].setCalculationOn(False)
        nodes[0].track({"bunch": bunch})
        assert bunch.xp(1) == before
        nodes[0].setCalculationOn(True)
        nodes[0].track({"bunch": bunch})
        assert bunch.xp(1) != before


def test_mpi_partitioned_fit():
    # Run this test alone under mpiexec too. The last rank is empty for any
    # multi-rank run, while the nonempty ranks carry unequal source weights.
    from orbit.core import orbit_mpi

    comm = orbit_mpi.mpi_comm.MPI_COMM_WORLD
    rank = orbit_mpi.MPI_Comm_rank(comm)
    size = orbit_mpi.MPI_Comm_size(comm)
    xy = uniform_disk(angle=0.4, center=(0.03, -0.02))
    z = np.linspace(-0.2, 0.2, 9)
    bunch = Bunch()
    bunch.getSyncParticle().kinEnergy(0.2)
    bunch.addPartAttr("macrosize")
    particles = [(x * (1.5 + zz), y, zz) for zz in z for (x, y) in xy]
    weights = [(1 + (i // 64) % 2) * 1e11 / len(particles) for i in range(len(particles))]
    for i, (x, y, zz) in enumerate(particles):
        if i % max(1, size - 1) == rank:
            j = bunch.addParticle(x, 0, y, 0, zz, 0)
            bunch.partAttrValue("macrosize", j, 0, weights[i])
    # Every rank holds a full copy, so the reductions see size identical
    # copies: the same shape with size times the charge.
    replicated = make_bunch(particles, weights)
    for solver in SOLVERS:
        parallel_calc, replicated_calc = solver(8, 6), solver(8, 6)
        parallel_calc.bunchAnalysis(bunch)
        replicated_calc.bunchAnalysis(replicated)
        assert parallel_calc.getZLimits() == replicated_calc.getZLimits()
        for p in [(0.03, -0.02, 0.0), (0.05, -0.01, 0.13), (1.0, 2.0, -0.18)]:
            np.testing.assert_allclose(
                size * np.array(parallel_calc.calculateField(*p)),
                replicated_calc.calculateField(*p),
                rtol=1e-10,
            )
        parallel_calc.trackBunch(bunch, 0.1)
        if size > 1 and rank == size - 1:
            assert bunch.getSize() == 0
    if rank == 0:
        bunch.partAttrValue("macrosize", 0, 0, -1.0)
    with pytest.raises(ValueError):
        SpaceChargeCalcUnifEllipse2DSliceBySlice(2, 4).bunchAnalysis(bunch)


@pytest.fixture(scope="module")
def benchmarks():
    path = Path(__file__).resolve().parents[3] / "examples/SpaceCharge/scUnifEllipse/benchmark.py"
    pytest.importorskip("scipy")
    return runpy.run_path(str(path))


def test_longitudinal_pic_benchmark(benchmarks):
    # PIC shot noise dominates the differences; 100k particles keep it low.
    result = benchmarks["longitudinal_pic_benchmark"](particles=100000)
    errors = result["relative_rms_kick_error"]
    # Each ellipse model agrees with its PIC counterpart ...
    assert errors["2p5D"] < 0.04
    assert errors["slice_by_slice"] < 0.04
    # ... and the models differ, since the transverse size depends on z.
    assert result["relative_rms_kick_difference_2p5D_vs_slice_by_slice"] > 0.07


def test_tail_slices_dominated_by_one_particle_stay_bounded():
    # Regression: an end slice holding one distant tail particle has a
    # covariance made of rounding noise, (x - (w*x)/w)^2 ~ ulp^2, which need
    # not be exactly singular. It must use the bunch covariance rather than
    # ellipses ~1e-19 m wide with enormous fields.
    rng = np.random.default_rng(42)
    core = np.column_stack((rng.normal(size=(4000, 2)) * 0.002, rng.normal(size=4000)))
    tail = [(-0.0005564925056889931, -0.0038564859885106455, -12.0)]
    bunch = make_bunch(np.concatenate((core, tail)))
    bunch.macroSize(5e11 / 50000)
    sliced = SpaceChargeCalcUnifEllipse2DSliceBySlice(16, 16)
    projected = SpaceChargeCalcUnifEllipse2p5D(16, 16)
    sliced.bunchAnalysis(bunch)
    projected.bunchAnalysis(bunch)
    points = np.concatenate((core, tail))
    fields = np.array([sliced.calculateField(*p) for p in points])
    reference = np.array([projected.calculateField(*p) for p in points])
    assert np.isfinite(fields).all()
    assert np.abs(fields).max() < 3 * np.abs(reference).max()
