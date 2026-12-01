"""Generate the simultaneous space–time refinement data for the star exterior experiment."""

import argparse
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from config_exterior import LEVELS, SAVE_INTERVAL, SUITE_DIR, SUMMARY_FILE, TARGET_TIMES, T_FINAL, run_name


def read_run(lines, gmres):
    """Collect iterations each step and retain the archived error sampling convention."""
    metrics = {
        "Exterior Error": "eulerian",
        "Lagrangian Value Error": "lagrangian_value",
    }
    errors = {}
    time = target = None
    gmres.write("Time\tIterations\n")
    iterations = 0
    completed = False
    for line in lines:
        if match := re.search(r"\bTime\s*=\s*([0-9.eE+\-]+)", line):
            time = float(match[1])
            # The manuscript data retain the last sample within 0.01 of each target.
            target = next((t for t in TARGET_TIMES if abs(time - t) < 0.01), None)
        elif match := re.search(r"GMRES Iterations:\s*(\d+)", line):
            count = int(match[1])
            gmres.write(f"{time:.6f}\t{count}\n")
            iterations += 1
            if target is not None:
                errors.setdefault(target, {})["gmres_iterations"] = count
        elif ": L2=" in line and target is not None:
            label, values = line.strip().split(":", 1)
            if label in metrics:
                fields = re.findall(r"(\w+)=\s*([0-9.eE+\-]+)", values)
                errors.setdefault(target, {})[metrics[label]] = {
                    name.lower(): float(value) for name, value in fields
                }
        elif "Time Loop Completed" in line:
            completed = True
    return errors, iterations, completed


def run_level(nx, suite_dir, makefile):
    dt = LEVELS[nx]
    nsteps = round(T_FINAL / dt)
    save_every = round(SAVE_INTERVAL / dt)
    name = run_name(nx)
    print(f"Running N={nx} with {nsteps} time steps", flush=True)

    with TemporaryDirectory(prefix=f".{name}-", dir=suite_dir) as temp:
        build = Path(temp) / "build"
        data = Path(temp) / "data"
        build.mkdir()
        data.mkdir()
        subprocess.run(["make", "-f", str(makefile), f"N={nx}"], cwd=build, check=True)
        log = Path(temp) / "solver.log"
        with log.open("w") as output:
            result = subprocess.run(
                [str(build / "test_spacetime_exterior"), str(dt), str(nsteps), str(save_every)],
                cwd=data, stdout=output, stderr=subprocess.STDOUT,
            )
        with log.open() as stream, (data / "gmres_iterations.txt").open("w") as gmres:
            errors, iterations, completed = read_run(stream, gmres)
        if result.returncode or not completed or iterations != nsteps or set(errors) != set(TARGET_TIMES):
            tail = "\n".join(log.read_text(errors="replace").splitlines()[-20:])
            raise SystemExit(f"Simulation did not complete at N={nx}. Last log output:\n{tail}")
        data.rename(suite_dir / name)

    return {
        "nx": nx,
        "npts": 5 * nx // 2,
        "dt": dt,
        "nsteps": nsteps,
        "data_dir": f"{SUITE_DIR}/{name}",
        "errors": errors,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--levels", nargs="+", type=int, choices=LEVELS, default=list(LEVELS))
    parser.add_argument("--output-dir", type=Path, default=Path.cwd())
    args = parser.parse_args()
    suite_dir = args.output_dir.resolve() / SUITE_DIR
    if suite_dir.exists():
        parser.error(f"{suite_dir} already exists. Choose a fresh --output-dir.")
    suite_dir.mkdir(parents=True)

    makefile = Path(__file__).resolve().with_name("Makefile")
    runs = [run_level(nx, suite_dir, makefile) for nx in sorted(set(args.levels))]
    summary = suite_dir / SUMMARY_FILE
    summary.write_text(json.dumps(runs, indent=2) + "\n")
    print(f"Saved {summary}")


if __name__ == "__main__":
    main()
