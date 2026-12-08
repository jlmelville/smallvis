"""Run paired public fits and measure each child's resident high-water mark."""
import argparse
import csv
import os
import shutil
import subprocess
import sys
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument(
    "stage", type=Path, help="contains separate <build>-lib directories"
)
parser.add_argument("candidate", choices=["fused", "spectral"])
parser.add_argument("--pairs", type=int, default=4)
parser.add_argument(
    "--epoch", type=int, choices=[10, 100], help="score interval in updates"
)
args = parser.parse_args()
directory = Path("benchmarks/tsne-fft-passes")
method, epoch = (
    ("parseval", 100) if args.candidate == "fused" else ("rounded_three_field", 10)
)
study = args.candidate
if args.epoch is not None and args.epoch != epoch:
    epoch = args.epoch
    study += f"-epoch{epoch}"
output = directory / f"{study}-fits.csv"
with output.open("w", newline="") as fp:
    writer = csv.DictWriter(
        fp,
        lineterminator="\n",
        fieldnames=[
            "dataset",
            "build",
            "pair",
            "method",
            "epoch",
            "seconds",
            "peak_MiB",
            "kl",
        ],
    )
    writer.writeheader()
    for pair in range(1, args.pairs + 1):
        datasets = ["mnist", "fashion"]
        for dataset in datasets if pair % 2 else reversed(datasets):
            builds = ["baseline", args.candidate]
            if (pair % 2 == 1) != (dataset == "mnist"):
                builds.reverse()
            for build in builds:
                out = directory / "cache" / study / build
                dest = out / dataset
                dest.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(
                    Path("benchmarks/tsne-kernel-cache/cache")
                    / dataset
                    / "graph-hash.txt",
                    dest / "graph-hash.txt",
                )
                env = os.environ.copy()
                env.update(
                    R_LIBS=os.pathsep.join(
                        [str(args.stage.resolve() / f"{build}-lib"), env["R_LIBS"]]
                    ),
                    VECLIB_MAXIMUM_THREADS="1",
                    OPENBLAS_NUM_THREADS="1",
                    OMP_NUM_THREADS="1",
                )
                cmd = [
                    "Rscript",
                    "--vanilla",
                    "benchmarks/tsne-parseval/fit.R",
                    dataset,
                    method,
                    str(pair),
                    str(out),
                    str(epoch),
                ]
                proc = subprocess.Popen(cmd, env=env)
                _, status, usage = os.wait4(proc.pid, 0)
                proc.returncode = os.waitstatus_to_exitcode(status)
                if proc.returncode:
                    raise subprocess.CalledProcessError(proc.returncode, cmd)
                with (dest / f"{method}-{pair}.csv").open() as result:
                    (fit,) = csv.DictReader(result)
                peak_mib = usage.ru_maxrss / (
                    1024**2 if sys.platform == "darwin" else 1024
                )
                writer.writerow(
                    dict(
                        dataset=dataset,
                        build=build,
                        pair=pair,
                        method=method,
                        epoch=epoch,
                        seconds=fit["seconds"],
                        peak_MiB=peak_mib,
                        kl=fit["kl"],
                    )
                )
                fp.flush()
