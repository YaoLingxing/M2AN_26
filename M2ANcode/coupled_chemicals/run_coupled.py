"""Build and run the coupled chemistry solver for the manuscript figures."""

import argparse
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from config import LEVELS, SAVE_DT, T_FINAL


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--levels", nargs="+", type=int, choices=LEVELS, default=list(LEVELS))
    parser.add_argument("--final-time", type=float, default=T_FINAL)
    parser.add_argument("--output-dir", type=Path, default=Path.cwd())
    args = parser.parse_args()

    if not math.isfinite(args.final_time) or not 0 < args.final_time <= T_FINAL:
        parser.error(f"--final-time must be positive and at most {T_FINAL}")
    intervals = round(args.final_time / SAVE_DT)
    if not intervals or not math.isclose(args.final_time, intervals * SAVE_DT, abs_tol=1e-12):
        parser.error(f"--final-time must be a positive multiple of {SAVE_DT}")

    output_dir = args.output_dir.resolve()
    makefile = Path(__file__).resolve().with_name("Makefile")
    levels = sorted(set(args.levels))
    for nx in levels:
        destination = output_dir / f"Data_Manual_{nx}"
        if destination.exists():
            parser.error(f"{destination} already exists. Choose a fresh --output-dir.")

    output_dir.mkdir(parents=True, exist_ok=True)
    for nx in levels:
        dt = LEVELS[nx]
        save_every = round(SAVE_DT / dt)
        steps = intervals * save_every
        print(f"Running N={nx} with {steps} steps to t={args.final_time:g}", flush=True)
        with TemporaryDirectory(prefix=f".coupled-{nx}-", dir=output_dir) as temp:
            work = Path(temp)
            build = work / "build"
            data = work / "data"
            build.mkdir()
            data.mkdir()
            subprocess.run(["make", "-f", str(makefile), f"N={nx}"], cwd=build, check=True)
            log = data / "solver.log"
            with log.open("w") as stream:
                result = subprocess.run(
                    [str(build / "coupled_chemicals"), str(dt), str(steps), str(save_every)],
                    cwd=data,
                    stdout=stream,
                    stderr=subprocess.STDOUT,
                )
            with log.open("rb") as stream:
                stream.seek(max(0, log.stat().st_size - 4096))
                tail = stream.read().decode(errors="replace")
            if result.returncode or not tail.rstrip().endswith("Coupled solver completed."):
                raise SystemExit(f"Solver stopped at N={nx}. Last log output:\n{tail}")
            destination = output_dir / f"Data_Manual_{nx}"
            data.rename(destination)
        print(f"Saved {destination}", flush=True)


if __name__ == "__main__":
    main()
