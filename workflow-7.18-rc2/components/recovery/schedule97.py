"""Compare a fixed read-length choice with always using Joint recovery on small paired inputs."""

import argparse
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import signal
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
MODEL = "719c16b8e4b775900d8955ea84a8e06ae3a3bf0f4c73635c561b042b9d759712"
EXTRA = "91da84af4d6d6ddaf5545fdf4a27367449c41eb2997f0fd6ab1e8a47f88a16d3"
SEVEN = "43389e5eacac5cb669abd246723ea64686c6e665e8e006c76e217bfd18d4f5e9"
DIST = "91e3414f4562532a156faf40eac7449d49447bc1dc17a53ba0622554b57172f6"
RECOVER = "22ab16e744f32f9d1f8c520ee5215ec3211cf078879c105f96f320db312e9c60"
PRIMARY = "Length 125"
SECONDARY = "Length 112"
EARLY = "Single 112"
POLICIES = ["short125", "joint"]


def need(value, reason):
    if not value:
        raise ValueError(reason)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verified_module():
    path = ROOT / "recover93.py"
    need(
        not path.is_symlink() and sha(path) == RECOVER,
        "Unexpected lookup implementation",
    )
    spec = importlib.util.spec_from_file_location("verified_recovery", path)
    rec = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(rec)
    return rec


def verify_package(root, pin):
    sums = root / "SHA256SUMS"
    need(sums.is_file() and not sums.is_symlink(), "Missing package inventory")
    items = {}
    for s in sums.read_text(encoding="ascii").splitlines():
        h, k = s.split("  ", 1)
        need(
            k not in items and k == Path(k).name and k not in ("", ".", ".."),
            "Invalid member",
        )
        items[k] = h
    canonical = json.dumps(items, sort_keys=True, separators=(",", ":")).encode()
    need(hashlib.sha256(canonical).hexdigest() == pin, "Wrong package")
    for k, h in items.items():
        p = root / k
        need(
            p.is_file() and not p.is_symlink() and sha(p) == h,
            "Changed package file " + k,
        )
    return pin


def records(path, side):
    with path.open("rb") as f:
        while title := f.readline():
            fields = title.rstrip(b"\r\n").split()
            need(fields and fields[0].startswith(b"@"), "Invalid FASTQ identifier")
            tag = fields[0][1:]
            if tag.endswith((b"/1", b"/2")):
                need(tag[-1:] == side, "Mates are reversed")
                tag = tag[:-2]
            if len(fields) > 1 and fields[1].startswith((b"1:", b"2:")):
                need(fields[1][:1] == side, "Reversed mate labels")
            text = f.readline().rstrip(b"\r\n").upper()
            plus = f.readline()
            quality = f.readline().rstrip(b"\r\n")
            need(
                tag
                and 100 <= len(text) <= 150
                and text.strip(b"N")
                and not text.strip(b"ACGTN")
                and plus.startswith(b"+")
                and len(quality) == len(text)
                and all(33 <= j <= 126 for j in quality),
                "Unsupported FASTQ record",
            )
            yield tag, len(text)


def inspect(paths):
    need(
        len(paths) == 2
        and all(p.is_file() for p in paths)
        and not paths[0].samefile(paths[1]),
        "Distinct mate files required",
    )
    n = 0
    width = None
    for (a, w), (b, r) in zip(
        records(paths[0], b"1"), records(paths[1], b"2"), strict=True
    ):
        if width is None:
            width = w
        need(a == b and w == r == width, "Unpaired or mixed-width records")
        n += 1
    need(n > 0, "Empty mate files")
    return dict(width=width, pairs=n, inputs=[sha(x) for x in paths])


def joint(width, policy):
    need(
        type(width) is int and 100 <= width <= 150 and policy in POLICIES,
        "Unknown rule or length",
    )
    return policy == "joint" or width <= 125


def choice(width, bound=125):
    need(
        type(width) is int and 100 <= width <= 150 and bound in (112, 125),
        "Unexpected width",
    )
    return "Joint recovery" if width <= bound else "Rapid recovery"


def rapid_inputs(rec, extra, info):
    doc = json.loads((extra / "run.json").read_bytes())
    p = rec.verified(
        extra / "rapid3" / "decisions.json", doc["original"]["decisions.json"]
    )
    q = rec.verified(extra / "decisions.json", doc["outputs"]["decisions.json"])
    a = q["alternative"]
    prior = rec.to_links(p["chosen"])
    context = rec.to_links(a["chosen"])
    need(
        doc["inputs"] == info["inputs"]
        and p["pairs"] == q["pairs"] == doc["pairs"] == info["pairs"]
        and prior == set(map(tuple, q["comparison"]["prior"]))
        and context == set(map(tuple, q["comparison"]["replacement"])),
        "Unverified alternative",
    )
    rows = [
        [v["owner"], v["word"], v["score"], v["intact"]]
        for v in a["candidates"]
        if v["score"] >= 0.425
    ]
    return prior, context, set(), p["candidates"], rows


def invoke(script, args, dest):
    start = time.perf_counter()
    log = dest / (script.stem + ".log")
    with log.open("xb") as f:
        result = subprocess.run(
            [sys.executable, "-IB", script, *args], stdout=f, stderr=subprocess.STDOUT
        )
    if result.returncode:
        with log.open("rb") as f:
            f.seek(max(0, log.stat().st_size - 1200))
            print(f.read().decode(errors="replace"), file=sys.stderr)
        result.check_returncode()
    return time.perf_counter() - start


def execute_stages(jobs, dest, overlap):
    """Run one or two original commands. Keep all workers in the caller's group."""
    interrupted = []

    def cancel(number, frame):
        interrupted.append(number)

    def call(script, args):
        need(not interrupted, "Recovery cancelled before stage startup")
        return invoke(script, args, dest)

    concurrent = overlap and len(jobs) == 2
    mode = "single" if len(jobs) == 1 else ("overlap" if concurrent else "serial")
    start = time.perf_counter()
    saved = {}
    try:
        # A signal sent only to this supervisor requests a graceful stop. A signal
        # sent to the process group reaches the children and their workers directly.
        for sig in (signal.SIGINT, signal.SIGTERM):
            saved[sig] = signal.signal(sig, cancel)
        if concurrent:
            from concurrent.futures import ThreadPoolExecutor

            # Each worker owns a blocking subprocess.run and a separate on-disk log.
            # Exiting the pool waits for *both*, including on a failed launch.
            with ThreadPoolExecutor(max_workers=2) as pool:
                tasks = {k: pool.submit(call, *v) for k, v in jobs.items()}
                times = {k: job.result() for k, job in tasks.items()}
        else:
            times = {k: call(*v) for k, v in jobs.items()}
    finally:
        for sig, old in saved.items():
            signal.signal(sig, old)
    need(not interrupted, "Recovery cancelled while running stages")
    return times, dict(
        overlap_requested=overlap,
        schedule=mode,
        wall_seconds=time.perf_counter() - start,
    )


def run(inputs, policy, extra, seven, dist, table, dest, *, overlap=False):
    need(not dest.exists() and not dest.is_symlink(), "A fresh destination is required")
    rec = verified_module()
    info = inspect(inputs)
    use = joint(info["width"], policy)
    need(
        not dest.is_relative_to(extra) and not dest.is_relative_to(ROOT),
        "Choose a separate output directory",
    )
    pins = dict(additions=verify_package(extra, EXTRA), lookup=RECOVER)
    model = rec.verified(table, MODEL)
    if use:
        need(
            seven is not None
            and dist is not None
            and not dest.is_relative_to(seven)
            and not dest.is_relative_to(dist),
            "7.17 and 7.12 are required on this branch",
        )
        pins["seven"] = verify_package(seven, SEVEN)
        need(sha(dist / "SHA256SUMS") == DIST, "Unexpected baseline")
        pins["release"] = DIST
    dest.mkdir(parents=True, exist_ok=False)
    add = dest / "additions"
    command = ["--input-files", *inputs, "--output-folder"]
    jobs = {"additions": (extra / "runadd64.py", [*command, add])}
    if use:
        place = dest / "seven"
        jobs["seven"] = (seven / "run717.py", ["--dist", dist, *command, place])
    times, execution = execute_stages(jobs, dest, overlap)
    if use:
        proof = json.loads((place / "run.json").read_bytes())
        need(
            sha(place / "7.17" / "zuck717.json") == proof["receipt_sha256"]
            and proof["release"] == DIST,
            "Unexpected 7.17 receipt",
        )
        hashes, args = rec.files(add, place / "7.17")
        need(hashes == info["inputs"], "Ordered inputs changed")
        mode = rec.JOINT
    else:
        args = rapid_inputs(rec, add, info)
        mode = rec.RAPID
    selected, evidence = rec.resolve(model, *args)
    links = selected[mode]
    need(
        links >= args[1]
        and [sha(x) for x in inputs] == info["inputs"]
        and sha(table) == MODEL,
        "Inputs or table changed",
    )
    with (dest / "links.tsv").open("x", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["repeat", "spacer"])
        writer.writerows(sorted(links))
    with (dest / "decisions.json").open("x") as stream:
        json.dump(evidence[mode], stream, sort_keys=True, allow_nan=False)
    outputs = {k: sha(dest / k) for k in ["links.tsv", "decisions.json"]}
    record = dict(
        **info,
        policy=policy,
        method=mode,
        table=MODEL,
        pins=pins,
        seconds=times,
        execution=execution,
        outputs=outputs,
        links=len(links),
        words=len(rec.words(links)),
        script=sha(ROOT / "schedule97.py"),
    )
    with (dest / "run.json").open("x") as stream:
        json.dump(record, stream, sort_keys=True, allow_nan=False)
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-files", type=Path, nargs=2, required=True)
    parser.add_argument("--policy", choices=POLICIES, default=POLICIES[0])
    parser.add_argument("--overlap-stages", action="store_true")
    parser.add_argument("--additions", type=Path, required=True)
    parser.add_argument("--seven", type=Path)
    parser.add_argument("--dist", type=Path)
    parser.add_argument("--table", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    need(not args.output.is_symlink(), "Output link")
    print(
        json.dumps(
            run(
                [p.resolve() for p in args.input_files],
                args.policy,
                args.additions.resolve(),
                args.seven.resolve() if args.seven else None,
                args.dist.resolve() if args.dist else None,
                args.table.resolve(),
                args.output.resolve(),
                overlap=args.overlap_stages,
            ),
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
