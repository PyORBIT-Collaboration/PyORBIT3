"""Compare 3D uniform-ellipsoid space charge with 3D FFT PIC in a FODO cell.

Run from the repository root:
    python examples/SpaceCharge/scUnifEllipse/fodo_3d.py --turns 20
    python examples/SpaceCharge/scUnifEllipse/fodo_3d.py --distribution kv --ellipses 1
    mpiexec -n 4 python examples/SpaceCharge/scUnifEllipse/fodo_3d.py

The 3D counterpart of fodo.py, which it reuses for the lattice, the matched
initial bunch, the statistics and the final x-x' plot. Both solvers compute
the full 3D field and kick x', y' and dE:

    ellipse  SpaceChargeCalcUnifEllipse: nested, axis-aligned uniform
             ellipsoids fitted to the bunch moments
    pic      SpaceChargeCalc3D: free-space 3D FFT PIC

The bunch is short (--bunch-length is sqrt(12)*rms(z), default 2 cm), so the
field is genuinely three-dimensional and the PIC cells stay reasonably shaped.
Both solvers work in the bunch rest frame, where lengths along z grow by gamma.
The ellipsoid model has no tilt, which suits this uncoupled lattice.

--particles is the global count; the same seeded sample is partitioned across
ranks. Timing includes tracking and its MPI collectives, and reports the
maximum cumulative time across ranks. Both solvers run in C++.
"""

import argparse
import math
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fodo  # noqa: E402  (the 2D comparison, reused for its helpers)

from orbit.core import orbit_mpi  # noqa: E402
from orbit.core.bunch import Bunch, BunchTwissAnalysis  # noqa: E402
from orbit.core.spacecharge import SpaceChargeCalc3D, SpaceChargeCalcUnifEllipse  # noqa: E402
from orbit.space_charge.sc3d import setSC3DAccNodes, setUniformEllipsesSCAccNodes  # noqa: E402

COMM, RANK, MAX, reduce = fodo.COMM, fodo.RANK, fodo.MAX, fodo.reduce

COLUMNS = ["rms_x[mm]", "rms_y[mm]", "rms_z[mm]", "emit_x[mm mrad]", "emit_y[mm mrad]", "rms_dE[keV]"]
SCALE = np.array([1e3, 1e3, 1e3, 1e6, 1e6, 1e6])


def statistics(bunch):
    analysis = BunchTwissAnalysis()
    analysis.analyzeBunch(bunch)
    return np.array([
        math.sqrt(analysis.getCorrelation(0, 0)),
        math.sqrt(analysis.getCorrelation(2, 2)),
        math.sqrt(analysis.getCorrelation(4, 4)),
        analysis.getEmittance(0),
        analysis.getEmittance(1),
        math.sqrt(analysis.getCorrelation(5, 5)),
    ])


def make_calculator(label, args):
    if label == "ellipse":
        return SpaceChargeCalcUnifEllipse(args.ellipses), setUniformEllipsesSCAccNodes
    return SpaceChargeCalc3D(args.grid, args.grid, args.grid), setSC3DAccNodes


def run_solver(label, initial, args):
    bunch = Bunch()
    initial.copyBunchTo(bunch)
    lattice = fodo.make_lattice(args.parts)
    calculator, insert = make_calculator(label, args)
    nodes = insert(lattice, 0, calculator)
    if RANK == 0:
        print(f"\n# {label}: {type(calculator).__name__}, kicks/turn={len(nodes)}", flush=True)
        print("turn " + " ".join(f"{c:>15s}" for c in COLUMNS) + "  tracking_s", flush=True)
    history = []
    local_total = 0.0
    for turn in range(args.turns + 1):
        elapsed = 0.0
        if turn:
            orbit_mpi.MPI_Barrier(COMM)
            start = perf_counter()
            lattice.trackBunch(bunch)
            elapsed = perf_counter() - start
            local_total += elapsed
        turn_seconds = reduce(float(elapsed), MAX)
        values = statistics(bunch)
        history.append(values)
        if RANK == 0:
            print(f"{turn:4d} " + " ".join(f"{v:15.6f}" for v in values * SCALE) + f" {turn_seconds:10.6f}",
                  flush=True)
    total = reduce(float(local_total), MAX)
    if RANK == 0:
        per_turn = total / args.turns if args.turns else 0.0
        print(f"# {label}: tracking total={total:.6f} s, mean/turn={per_turn:.6f} s", flush=True)
    return np.array(history), total, bunch


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--turns", type=int, default=20)
    parser.add_argument("--particles", type=int, default=50000, help="global even number of macroparticles")
    parser.add_argument("--ellipses", type=int, default=16)
    parser.add_argument("--grid", type=int, default=64, help="PIC grid points per dimension")
    parser.add_argument("--parts", type=int, default=8, help="integration parts per lattice element")
    parser.add_argument("--intensity", type=float, default=2e10)
    parser.add_argument("--bunch-length", type=float, default=0.02, help="sqrt(12)*rms(z) [m]")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--distribution", choices=["gaussian", "kv"], default="gaussian")
    parser.add_argument("--longitudinal", choices=["gaussian", "uniform"], default="gaussian")
    parser.add_argument("--solver", choices=["both", "ellipse", "pic"], default="both")
    parser.add_argument("--bins", type=int, default=128, help="x-x' plot grid size")
    parser.add_argument("--plot", default="fodo_3d_xxp.png", help="x-x' plot file; empty to skip")
    args = parser.parse_args()
    if (args.particles < 4 or args.particles % 2 or args.ellipses < 1 or args.parts < 2 or args.grid < 8
            or args.turns < 0 or args.intensity <= 0 or args.bunch_length <= 0 or args.bins < 8):
        parser.error("use an even particle count >=4, positive ellipses/intensity/bunch length, "
                     "parts >=2, grid/bins >=8 and turns >=0")
    args.model = "3d"  # Used by fodo.plot_phase_space for the title.
    initial = fodo.make_bunch(args)
    if RANK == 0:
        print(f"# 3D, {args.distribution} transverse, {args.longitudinal} z, bunch length={args.bunch_length} m, "
              f"global N={args.particles}, MPI ranks={fodo.SIZE}, ellipses={args.ellipses}, "
              f"PIC={args.grid}^3")
        print("# Timings exclude setup, diagnostics and printing; total is maximum across ranks.", flush=True)
    labels = ("ellipse", "pic") if args.solver == "both" else (args.solver,)
    results = {label: run_solver(label, initial, args) for label in labels}
    if RANK == 0 and args.solver == "both":
        left, ellipse_seconds, _ = results["ellipse"]
        right, pic_seconds, _ = results["pic"]
        print("\n# Differences: (ellipse/PIC-1)*100")
        print("turn " + " ".join(f"{'d' + c.split('[')[0] + '[%]':>12s}" for c in COLUMNS))
        # rms(dE) starts at zero, where a relative difference is undefined.
        relative = np.divide(left, right, out=np.ones_like(left), where=right != 0)
        for turn, differences in enumerate(100 * (relative - 1)):
            print(f"{turn:4d} " + " ".join(f"{v:12.3f}" for v in differences))
        if ellipse_seconds > 0:
            print(f"# PIC/ellipse tracking time ratio: {pic_seconds / ellipse_seconds:.3f}")
    if args.plot:
        # Collective: every rank bins its particles.
        x, xp, densities = fodo.phase_space_density([results[label][2] for label in labels], args.bins)
        if RANK == 0:
            names = {"ellipse": "Uniform ellipsoids", "pic": "3D FFT PIC"}
            fodo.plot_phase_space(x, xp, densities, [names[label] for label in labels], args)


if __name__ == "__main__":
    main()
