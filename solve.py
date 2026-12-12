"""Construct donor layouts and combine improving components using one solver."""
import argparse
import os
import re
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def construct(binary, design, output, mode, *donors):
    run = subprocess.run([binary, design, output, mode, *donors], text=True,
                         stdout=subprocess.PIPE, check=True)
    for line in run.stdout.splitlines():
        if line.startswith(("bit construction:", "crossover components", "stage wire-median",
                            "shared initialization:", "Bit donor could not", "joint banks ")):
            print(line, flush=True)
    costs = re.findall(r"^construction cost (\S+)$", run.stdout, re.MULTILINE)
    if not costs or not output.is_file():
        raise RuntimeError(f"{mode} did not produce a scored layout")
    return float(costs[-1])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("method", nargs="?", default="blend",
                        choices=["mirror", "anchor", "packs", "blend", "metric", "recombine", "bits"])
    parser.add_argument("design", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--binary", type=Path, default=ROOT / "build" / "mbff")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(dir=args.output.resolve().parent) as tmp:
        base, trial, bits = (Path(tmp) / name for name in ("base.out", "trial.out", "bits.out"))
        if args.method == "blend" and os.name == "posix":
            construct(args.binary, args.design, trial, "shared", base, bits)
            winner = trial
        elif args.method in ("blend", "recombine"):
            construct(args.binary, args.design, base, "mirror" if args.method == "blend" else "anchor")
            donors = [base]
            if args.method == "blend":
                try:
                    construct(args.binary, args.design, bits, "bits")
                except subprocess.CalledProcessError as error:
                    if error.returncode != 3:
                        raise
                    print("Bit donor could not be legalized; continuing with the mirror donor.")
                else:
                    donors.append(bits)
            construct(args.binary, args.design, trial, "blend", *donors)
            winner = trial
        else:
            standard = construct(args.binary, args.design, base, "combined")
            alternative = construct(args.binary, args.design, trial, args.method)
            winner = trial if alternative < standard - 1e-7 else base
        winner.replace(args.output)


if __name__ == "__main__":
    main()
