#!/usr/bin/env python3
"""Compare Rapid 3 with an added repeat search and preserve every original call."""

# ruff: noqa: E402
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from runoptimized import verify as parent, compute, run as baseline
from runrapid import require, sha, export, plain
from wide19 import collect
from augment64 import EXTRA, combine, rules

VERSION = "Zuck additive repeat search 1"
EXTRA_FILES = (
    "runadd64.py augment64.py testaugment64.py add64.json add64.json.gz".split()
)


def verify(root):
    hashes = parent(root)
    require(set(EXTRA_FILES) <= set(hashes), "Missing additional search files")
    policy = json.loads((root / "add64.json").read_bytes())
    require(
        policy["version"] == VERSION
        and policy["extra"] == EXTRA
        and policy["rule"] == rules()[policy["choice"]]
        and policy["base"] == {k: v for k, v in hashes.items() if k not in EXTRA_FILES},
        "Invalid extension",
    )
    return hashes, policy


def join(extra, chosen):
    return dict(
        pairs=extra["pairs"],
        chosen=dict(
            repeat=sorted({r for r, s in chosen["retained"]}),
            spacer=sorted({s for r, s in chosen["retained"]}),
            links=[
                dict(repeat=r, spacer=s, repeat_primary=1)
                for r, s in chosen["retained"]
            ],
        ),
        comparison=chosen,
        alternative=extra,
    )


class PairedDiscovery:
    """Hold only the common first pass for these two consumers of one library."""

    def __init__(self):
        self.uses = 0

    @staticmethod
    def fingerprint(record):
        return hashlib.sha256(
            json.dumps(
                record, sort_keys=True, allow_nan=False, separators=(",", ":")
            ).encode()
        ).digest()

    def __call__(self, scanner, index, paths, settings, model, gate):
        require(self.uses < 2, "Unexpected discovery request")
        # Each consumer decodes its own input names and loads its own model objects.
        # Compare ordered content and settings. The downstream policies may differ.
        key = (scanner, index, tuple(sha(p) for p in paths), settings, model, gate)
        if self.uses == 0:
            self.key = key
            self.record = collect(scanner, index, paths, settings, model, gate)
            self.proof = self.fingerprint(self.record)
        else:
            require(key == self.key, "Different discovery inputs")
            require(self.fingerprint(self.record) == self.proof, "Discovery modified")
        self.uses += 1
        return self.record

    def finish(self):
        require(self.uses == 2, "Incomplete discovery sharing")
        require(self.fingerprint(self.record) == self.proof, "Discovery modified")
        self.record = self.key = None


def run(paths, dest):
    require(
        not dest.exists() and not dest.is_symlink() and not dest.is_relative_to(ROOT),
        "Use a new research directory outside the package",
    )
    require(
        len(paths) == 2
        and all(p.is_file() for p in paths)
        and not paths[0].samefile(paths[1]),
        "Use two distinct files",
    )
    pins, policy = verify(ROOT)
    settings = json.loads((ROOT / "settings.json").read_bytes())
    model, gate, parts = [
        json.loads(gzip.decompress((ROOT / k).read_bytes()))
        for k in ("forest.json.gz", "gate.json.gz", "context.json.gz")
    ]
    require(
        parts["owner"] is None and parts["link"] is not None, "Wrong Rapid 3 models"
    )
    components = dict(
        link=parts["link"],
        owner=json.loads(gzip.decompress((ROOT / "add64.json.gz").read_bytes())),
    )
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        normal = root / "rapid3"
        shared = PairedDiscovery()
        proof = baseline(paths, normal, 3, collector=shared)
        prior = json.loads((normal / "decisions.json").read_bytes())
        audit = json.loads((normal / "context.json").read_bytes())
        extra, timing, info = compute(
            ROOT / "rapid18",
            ROOT / "seed19",
            ROOT / "evidence20",
            plain(paths, root),
            settings,
            model,
            gate,
            EXTRA,
            components,
            3,
            collector=shared,
        )
        shared.finish()
        require(
            extra["pairs"] == proof["pairs"]
            and info["scan"] == audit["scan"]
            and proof["inputs"] == [sha(p) for p in paths]
            and verify(ROOT) == (pins, policy),
            "Input or model drift",
        )
        choices = combine(prior, extra, policy["rule"])
        result = join(extra, choices)
        outputs = export(dest, result)
        with (dest / "context-extra.json").open("x") as f:
            json.dump(info, f, sort_keys=True, allow_nan=False)
        outputs["context-extra.json"] = sha(dest / "context-extra.json")
        shutil.copytree(normal, dest / "rapid3")
    require(
        all(sha(dest / k) == v for k, v in outputs.items())
        and all(sha(dest / "rapid3" / k) == v for k, v in proof["outputs"].items()),
        "Output drift",
    )
    doc = dict(
        version=VERSION,
        inputs=proof["inputs"],
        pairs=proof["pairs"],
        package=proof["package"],
        original=proof["outputs"],
        outputs=outputs,
        policy=policy["choice"],
        extra_links=len(choices["extra"]),
        extra_words=len({s for r, s in choices["extra"]}),
        warnings=proof["warnings"],
        times=dict(earlier=proof["times"], additional=timing),
    )
    with (dest / "run.json").open("x") as f:
        json.dump(doc, f, sort_keys=True, allow_nan=False)
    return doc


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-files", type=Path, nargs=2, required=True)
    parser.add_argument("--output-folder", type=Path, required=True)
    args = parser.parse_args()
    require(not args.output_folder.is_symlink(), "Output link")
    print(
        json.dumps(
            run([p.resolve() for p in args.input_files], args.output_folder.resolve()),
            sort_keys=True,
            allow_nan=False,
        )
    )
