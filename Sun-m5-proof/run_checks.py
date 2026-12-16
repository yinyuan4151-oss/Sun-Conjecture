"""Reproduce the computational parts of the proof from this directory.

With --rebuild, reconstruct the supplied tables with a second method.
With --samples, also run direct examples for the local arguments.
With --cross-checks, repeat the finite and interval proofs and check the
prime sums and lattices.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shlex
from subprocess import run
import sys
from tempfile import TemporaryDirectory
from threading import Lock

ROOT = Path(__file__).resolve().parent
OUTPUT = Lock()


def call(*parts, **kwargs):
    command = [str(x) for x in parts]
    with OUTPUT:
        print("+ " + shlex.join(command), flush=True)
    run(command, check=True, cwd=ROOT, **kwargs)


def script(name, *args, **kwargs):
    call(sys.executable, "-B", name + ".py", *args, **kwargs)


def run_checks(temp, args):
    if args.rebuild:
        paths = [temp / f"independent-{i}.jsonl" for i in range(args.jobs)]

        def rebuild(i):
            script("recheck", paths[i], 58000, args.jobs, i)

        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            list(pool.map(rebuild, range(args.jobs)))
        script("recheck", "--compare", 58000, *paths)
    script("det_check")
    script("audit_data")
    script("verify", 10**10)
    script("trace_check", 23, 97000, "--audit")
    exe = temp / "intervals"
    call(args.cxx, "-std=c++17", "-O3", "intervals.cpp", "-o", exe)
    inputs = temp / "input.txt"
    with inputs.open("wb") as file:
        script("intervals", stdout=file)
    with inputs.open("rb") as file:
        call(exe, stdin=file)
    if args.cross_checks:
        script("audit_det")
        script("second_finite", "--cxx", args.cxx)
        script("dual_check")
        script("audit_grid", "--cxx", args.cxx)
    if args.samples:
        script("audit_finite")
        script("audit_local", "--large")
    if args.rebuild:
        print("Passed all computational checks, including reconstruction.")
    else:
        print("Passed the computational checks using the supplied prime tables.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cxx", default="c++", help="C++17 compiler")
    parser.add_argument(
        "--rebuild",
        action="store_true",
        help="reconstruct and compare the entire prime table (much slower)",
    )
    parser.add_argument("--jobs", type=int, default=1, help="processes for --rebuild")
    parser.add_argument("--samples", action="store_true", help="extra local tests")
    parser.add_argument(
        "--cross-checks",
        action="store_true",
        help="additional independent verifications",
    )
    args = parser.parse_args()
    if not 1 <= args.jobs <= 5870:
        parser.error("--jobs must be between 1 and 5870")
    with TemporaryDirectory(prefix="sun-m5-") as tmp:
        run_checks(Path(tmp), args)


if __name__ == "__main__":
    main()
