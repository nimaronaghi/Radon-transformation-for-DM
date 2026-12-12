"""Command line: reproduce the studies, validate the estimators, analyze velocity samples."""

import argparse
from pathlib import Path

import matplotlib

from .data import read_velocities, synthetic_data
from .pipeline import run_analysis


def main(argv=None):
    # Headless exports for CLI runs; importing the library must preserve the
    # caller's backend so the Jupyter walkthrough can display figures inline.
    matplotlib.use("Agg")
    parser = argparse.ArgumentParser(
        prog="dm-radon",
        description="Directional dark-matter signals from velocity-space Radon transforms")
    sub = parser.add_subparsers(dest="command", required=True)
    reproduce = sub.add_parser("reproduce", help="regenerate the committed study figures and results")
    reproduce.add_argument("--output", type=Path, default=Path("results") / "reproduce")
    reproduce.add_argument("--quick", action="store_true",
                           help="coarse grids and few pseudo-experiments (smoke test)")
    helps = {"demo": "validate the particle and histogram estimators on a synthetic halo",
             "analyze": "Radon sky maps for your own velocity samples (NPZ)"}
    for name in ("demo", "analyze"):
        command = sub.add_parser(name, help=helps[name])
        command.add_argument("--output", type=Path, default=Path("results") / name)
        command.add_argument("--energies", type=float, nargs="+", default=[5., 20., 40.], metavar="KEV")
        command.add_argument("--dm-mass", type=float, default=100., help="dark-matter mass in GeV/c²")
        command.add_argument("--nucleus-mass", type=float, default=26.16,
                             help="nuclear mass in GeV/c² (default: approximate silicon mass)")
        command.add_argument("--bandwidth", type=float, default=25., help="Gaussian width in km/s")
        command.add_argument("--nlon", type=int, default=144)
        command.add_argument("--nlat", type=int, default=72)
        command.add_argument("--overwrite", action="store_true", help="replace generated products in output")
        if name == "demo":
            command.add_argument("--samples", type=int, default=16000)
            command.add_argument("--seed", type=int, default=2026)
        else:
            command.add_argument("input", type=Path, help="NPZ with velocities and JSON metadata")
            command.add_argument("--lab-velocity", type=float, nargs=3, metavar=("VX", "VY", "VZ"),
                                 help="observer velocity relative to Galactic-rest input, km/s")
    args = parser.parse_args(argv)
    if args.command == "reproduce":
        from .reproduce import run
        run(args.output, quick=args.quick)
        return 0
    try:
        data = synthetic_data(args.samples, args.seed) if args.command == "demo" else read_velocities(
            args.input, args.lab_velocity
        )
        report = run_analysis(
            data, args.output, energies=args.energies, dm_mass=args.dm_mass,
            nucleus_mass=args.nucleus_mass, bandwidth=args.bandwidth,
            nlon=args.nlon, nlat=args.nlat, overwrite=args.overwrite,
            reference=args.command == "demo",
        )
    except (ValueError, OSError, KeyError) as error:
        parser.exit(2, f"dm-radon: {error}\n")
    print(f"Saved {report['data']['kind']} maps and provenance to {args.output.resolve()}")
    return 0
