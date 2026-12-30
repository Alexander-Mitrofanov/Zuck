#!/usr/bin/env python3
"""Run the 7.16 research caller with new input files or a verified existing 7.11 baseline."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import os

HERE = Path(__file__).resolve().parent
MANIFEST = "91e3414f4562532a156faf40eac7449d49447bc1dc17a53ba0622554b57172f6"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verify(root):
    for line in (root / "SHA256SUMS").read_text().splitlines():
        h, k = line.split("  ", 1)
        p = root / k
        if p.parent != root or p.is_symlink() or digest(p) != h:
            raise ValueError("Package mismatch " + k)


def run(dist, mates, path, base=None, model=None):
    if (HERE / "SHA256SUMS").is_file():
        verify(HERE)
    if path.exists():
        raise FileExistsError("Use a new output directory")
    if digest(dist / "SHA256SUMS") != MANIFEST:
        raise ValueError("Unexpected Zuck 7.12 release")
    if not all(p.is_file() for p in mates) or mates[0].samefile(mates[1]):
        raise ValueError("Supply two distinct input files")
    if not model:
        model = HERE / "models.json.gz"
    if not model.is_file():
        raise ValueError("Missing model file")
    python = [sys.executable, "-IB"]
    env = dict(
        os.environ,
        PYTHONHASHSEED="0",
        LC_ALL="C",
        OMP_NUM_THREADS="4",
        OMP_THREAD_LIMIT="4",
        OPENBLAS_NUM_THREADS="1",
    )
    env.pop("PYTHONPATH", None)
    env.pop("PYTHONHOME", None)
    path.mkdir(parents=True, exist_ok=False)
    if base is None:
        baseline = path / "baseline"
        with (path / "baseline.log").open("xb") as log:
            subprocess.run(
                [
                    *python,
                    dist / "zuck.py",
                    "--input-files",
                    *mates,
                    "--output-folder",
                    baseline,
                ],
                env=env,
                cwd=path,
                check=True,
                stdout=log,
                stderr=subprocess.STDOUT,
            )
        base = baseline / "7.11"
    else:
        subprocess.run(
            [*python, dist / "zuck.py", "--verify"],
            env=env,
            cwd=path,
            check=True,
            stdout=subprocess.PIPE,
        )
    folder = path / "7.16"
    command = [
        *python,
        HERE / "caller16.py",
        "--result711",
        base,
        "--input-files",
        *mates,
        "--recruit79",
        dist / "components/79/recruit79",
        "--model",
        model,
        "--output",
        folder,
    ]
    job = subprocess.run(command, env=env, cwd=path, check=True, stdout=subprocess.PIPE)
    doc = json.loads(job.stdout)
    if doc != json.loads((folder / "zuck716.json").read_text()) or any(
        digest(folder / k) != v for k, v in doc["outputs"].items()
    ):
        raise ValueError("Export verification failed")
    if (HERE / "SHA256SUMS").is_file():
        verify(HERE)
    receipt = dict(
        directory=str(folder),
        version=doc["version"],
        release=MANIFEST,
        baseline=str(base),
        inputs=doc["inputs"],
        receipt_sha256=digest(folder / "zuck716.json"),
    )
    with (path / "run.json").open("x") as out:
        json.dump(receipt, out, sort_keys=True, indent=2)
    return receipt


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--dist", type=Path, required=True, help="Verified Zuck 7.12 release directory"
    )
    parser.add_argument(
        "--input-files", type=Path, nargs=2, required=True, metavar=("R1", "R2")
    )
    parser.add_argument("--output-folder", type=Path, required=True, help="New path")
    parser.add_argument(
        "--model", type=Path, help="Optional explicit path to the frozen models.json.gz"
    )
    parser.add_argument(
        "--result711",
        type=Path,
        help="Reuse a completed verified 7.11 result from the same mates",
    )
    a = parser.parse_args()
    print(
        json.dumps(
            run(
                a.dist.resolve(),
                [p.resolve() for p in a.input_files],
                a.output_folder.resolve(),
                a.result711.resolve() if a.result711 else None,
                a.model.resolve() if a.model else None,
            ),
            sort_keys=True,
        )
    )
