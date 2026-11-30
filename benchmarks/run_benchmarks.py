#!/usr/bin/env python3
"""Generate representative MD systems and benchmark md_run."""

import argparse
import csv
import math
import os
from pathlib import Path
import shutil
import statistics
import subprocess
import time


BENCHMARKS = (
    {
        "name": "direct-1000",
        "side": 10,
        "steps": 300,
        "ensemble": "nve",
        "electrostatics": "direct",
        "grid": 0,
    },
    {
        "name": "direct-4096",
        "side": 16,
        "steps": 150,
        "ensemble": "nve",
        "electrostatics": "direct",
        "grid": 0,
    },
    {
        "name": "pme-1000-grid32",
        "side": 10,
        "steps": 100,
        "ensemble": "nve",
        "electrostatics": "pme",
        "grid": 32,
    },
    {
        "name": "pme-4096-grid32",
        "side": 16,
        "steps": 60,
        "ensemble": "nve",
        "electrostatics": "pme",
        "grid": 32,
    },
    {
        "name": "pme-1000-grid64",
        "side": 10,
        "steps": 40,
        "ensemble": "nve",
        "electrostatics": "pme",
        "grid": 64,
    },
    {
        "name": "npt-1000",
        "side": 10,
        "steps": 150,
        "ensemble": "npt",
        "electrostatics": "direct",
        "grid": 0,
    },
)


def parse_arguments():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--executable",
        type=Path,
        default=Path("build-release/md_run"),
        help="md_run executable (default: build-release/md_run)",
    )
    parser.add_argument(
        "--output-directory",
        type=Path,
        default=Path("build/benchmarks"),
        help="generated inputs and CSV destination",
    )
    parser.add_argument(
        "--threads",
        default="1,2,4,8,10",
        help="comma-separated OpenMP thread counts",
    )
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument(
        "--pme-backend",
        choices=("cpu", "mlx"),
        default="cpu",
        help="PME reciprocal-space backend (default: cpu)",
    )
    parser.add_argument(
        "--only",
        default="",
        help="comma-separated benchmark names; empty runs the full matrix",
    )
    return parser.parse_args()


def write_system(directory, side):
    directory.mkdir(parents=True, exist_ok=True)
    particle_count = side**3
    spacing = (1.0 / 0.5) ** (1.0 / 3.0)
    box_length = spacing * side
    coordinates = []
    velocities = []
    for z_index in range(side):
        for y_index in range(side):
            for x_index in range(side):
                atom = len(coordinates) + 1
                coordinates.append(
                    (
                        spacing * (x_index + 0.5),
                        spacing * (y_index + 0.5),
                        spacing * (z_index + 0.5),
                    )
                )
                velocities.append(
                    (
                        0.03 * math.sin(atom),
                        0.03 * math.cos(2 * atom),
                        0.03 * math.sin(3 * atom),
                    )
                )
    velocity_mean = tuple(
        sum(velocity[component] for velocity in velocities) / particle_count
        for component in range(3)
    )

    coordinate_path = directory / "lattice.coordinates"
    with coordinate_path.open("w", encoding="utf-8") as stream:
        stream.write("molecular_dynamics_coordinates 1\n")
        stream.write("atoms {}\n".format(particle_count))
        stream.write("velocities T\n")
        stream.write("box\n")
        stream.write("{:.17e} 0.0 0.0\n".format(box_length))
        stream.write("0.0 {:.17e} 0.0\n".format(box_length))
        stream.write("0.0 0.0 {:.17e}\n".format(box_length))
        stream.write("state\n")
        for atom, (position, velocity) in enumerate(
            zip(coordinates, velocities), start=1
        ):
            centered_velocity = tuple(
                velocity[component] - velocity_mean[component]
                for component in range(3)
            )
            stream.write(
                "{} {} {} {} {} {} {}\n".format(
                    atom, *position, *centered_velocity
                )
            )
        stream.write("end_coordinates\n")

    topology_path = directory / "lattice.topology"
    with topology_path.open("w", encoding="utf-8") as stream:
        stream.write("molecular_dynamics_topology 1\n")
        stream.write("atoms {}\n".format(particle_count))
        stream.write("scales14 0.5 0.8333333333333333\n")
        stream.write("atom_records\n")
        for atom in range(1, particle_count + 1):
            charge = 0.25 if atom % 2 == 0 else -0.25
            stream.write(
                "{} Ar{} Ar {:.2f} ARG {} {}\n".format(
                    atom, atom, charge, atom, atom
                )
            )
        for section in (
            "bonds",
            "angles",
            "dihedrals",
            "impropers",
            "exclusions",
            "pairs14",
            "constraints",
            "rigid_waters",
        ):
            stream.write("{} 0\n".format(section))
        stream.write("end_topology\n")
    return particle_count


def write_configuration(directory, benchmark, pme_backend):
    configuration_path = directory / (benchmark["name"] + ".run")
    with configuration_path.open("w", encoding="utf-8") as stream:
        stream.write("molecular_dynamics_run 1\n")
        stream.write("coordinates lattice.coordinates\n")
        stream.write("topology lattice.topology\n")
        stream.write("force_field argon.ff\n")
        stream.write("ensemble {}\n".format(benchmark["ensemble"]))
        stream.write("timestep 0.001\n")
        stream.write("steps {}\n".format(benchmark["steps"]))
        stream.write("sample_every {}\n".format(benchmark["steps"]))
        stream.write("neighbor_skin 0.3\n")
        if benchmark["ensemble"] == "npt":
            stream.write("temperature 1.0\n")
            stream.write("friction 1.0\n")
            stream.write("langevin_seed 1001\n")
            stream.write("target_pressure 0.0\n")
            stream.write("barostat_interval 25\n")
            stream.write("maximum_log_volume_change 0.001\n")
            stream.write("barostat_seed 2001\n")
        stream.write(
            "electrostatics {}\n".format(benchmark["electrostatics"])
        )
        if benchmark["electrostatics"] == "pme":
            stream.write("pme_alpha 0.85\n")
            stream.write(
                "pme_grid {0} {0} {0}\n".format(benchmark["grid"])
            )
            stream.write("pme_backend {}\n".format(pme_backend))
        stream.write("trajectory none\n")
        stream.write("checkpoint none\n")
        stream.write("end_run\n")
    return configuration_path


def run_once(executable, configuration, threads):
    environment = os.environ.copy()
    environment["OMP_NUM_THREADS"] = str(threads)
    environment["OMP_DYNAMIC"] = "FALSE"
    start = time.perf_counter()
    completed = subprocess.run(
        [str(executable), str(configuration)],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.PIPE,
        env=environment,
        text=True,
    )
    elapsed = time.perf_counter() - start
    if completed.returncode != 0:
        raise RuntimeError(
            "{} failed with {}:\n{}".format(
                configuration.name, completed.returncode, completed.stderr
            )
        )
    return elapsed


def main():
    arguments = parse_arguments()
    if arguments.repeats < 1:
        raise SystemExit("--repeats must be positive")
    threads = [int(value) for value in arguments.threads.split(",")]
    if any(value < 1 for value in threads):
        raise SystemExit("thread counts must be positive")

    executable = arguments.executable.resolve()
    if not executable.is_file():
        raise SystemExit("executable does not exist: {}".format(executable))
    output_directory = arguments.output_directory.resolve()
    output_directory.mkdir(parents=True, exist_ok=True)
    selected_names = set(filter(None, arguments.only.split(",")))
    selected = [
        benchmark
        for benchmark in BENCHMARKS
        if not selected_names or benchmark["name"] in selected_names
    ]
    missing = selected_names - {benchmark["name"] for benchmark in selected}
    if missing:
        raise SystemExit("unknown benchmark names: {}".format(", ".join(sorted(missing))))

    systems = {}
    configurations = {}
    for benchmark in selected:
        side = benchmark["side"]
        directory = output_directory / ("lattice-{}".format(side))
        if side not in systems:
            systems[side] = write_system(directory, side)
            shutil.copyfile(
                Path(__file__).resolve().parents[1] / "data" / "argon.ff",
                directory / "argon.ff",
            )
        configurations[benchmark["name"]] = write_configuration(
            directory, benchmark, arguments.pme_backend
        )

    rows = []
    print("benchmark,threads,median_seconds,speedup")
    for benchmark in selected:
        configuration = configurations[benchmark["name"]]
        run_once(executable, configuration, threads[0])
        medians = {}
        for thread_count in threads:
            samples = []
            for repetition in range(1, arguments.repeats + 1):
                elapsed = run_once(executable, configuration, thread_count)
                samples.append(elapsed)
                rows.append(
                    {
                        "benchmark": benchmark["name"],
                        "particles": systems[benchmark["side"]],
                        "steps": benchmark["steps"],
                        "ensemble": benchmark["ensemble"],
                        "electrostatics": benchmark["electrostatics"],
                        "pme_backend": arguments.pme_backend
                        if benchmark["electrostatics"] == "pme"
                        else "none",
                        "grid": benchmark["grid"],
                        "threads": thread_count,
                        "repetition": repetition,
                        "seconds": "{:.9f}".format(elapsed),
                    }
                )
            medians[thread_count] = statistics.median(samples)
        baseline = medians[threads[0]]
        for thread_count in threads:
            median = medians[thread_count]
            print(
                "{},{},{:.6f},{:.3f}".format(
                    benchmark["name"], thread_count, median, baseline / median
                )
            )

    csv_path = output_directory / "timings.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print("raw timings: {}".format(csv_path))


if __name__ == "__main__":
    main()
