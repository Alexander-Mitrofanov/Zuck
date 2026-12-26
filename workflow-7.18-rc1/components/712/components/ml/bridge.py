"""Join Zuck 7.9 spacer proposals to corroborating CRASS family calls."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import tempfile
import xml.etree.ElementTree as ET

from context82 import canon, rc, candidates, normalize, tips

VERSION = "zuck79-crass-research-1"
CONTEXT = "50a4d0a42c4c323a301bddd4fa327aec27b5711cf0c53f10fe72c76a1f3dea66"
MAX_ADDITIONS = 4096
PACKAGE = {
    "README.md": "522bf2328a0334707e9c4ac119cbdc0b2c44a5febd899f211e54b66f5decd72b",
    "assembly79.py": "b2bf0063727dfe777acce84d9f14d6cb5bd00918a54ca8e339176cb2764862c6",
    "policy.json": "12c3c08e30086a72c66cdd9fe8cd9d2d72d12fb12d186803d51393ef6b7e291a",
    "policy79.py": "f18fddf6da6adff3df9c5f5800393567d546d090fa182a5b050c483e1643aaf8",
    "recruit79": "a6bf4a14e9a552293fdc37b10fe0aa2c32c9d3a58e592210fd2f1ba0f77786f5",
    "zuck79.py": "1aca0e496ad0b0d549155864a1f1595f59b6179e60c330eac8f6699f4f980f3e",
}


def check(ok, why):
    if not ok:
        raise ValueError(why)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def xml_groups(path):
    check(
        path.is_file() and path.stat().st_size <= 256 * 1024**2,
        "Invalid CRASS report size",
    )
    root = ET.parse(path).getroot()
    check(root.tag == "crispr", "Not a CRASS report")
    ids = set()
    out = []
    for group in root.findall("group"):
        gid = group.attrib["gid"]
        check(gid and gid not in ids, "Missing or duplicate group")
        ids.add(gid)
        parent = group.find("./data/spacers")
        check(parent is not None, "Missing spacer dictionary")
        words = [s.attrib["seq"].upper() for s in parent.findall("spacer")]
        if words:
            out.append(dict(repeat=group.attrib["drseq"].upper(), spacers=words))
    normalize(out)
    return out


def near(s, t):
    if len(t) < len(s):
        s, t = t, s
    if 10 * len(s) < 9 * len(t):
        return False
    for v in (s, rc(s)):
        for j in range(len(t) - len(s) + 1):
            if sum(a != b for a, b in zip(v, t[j:])) <= len(s) // 10:
                return True
    return False


def branch(z):
    if not (
        z["linked"]
        and z["direct"] >= 1
        and z["anchor"] >= 10
        and z["edits"] <= 1
        and not z["conflicts"]
        and not z["endpoint_collision"]
        and z["diversity"] >= 0.5
        and z["fragments"] >= 2
        and z["offsets"] >= 2
        and z["qmin"] >= 25
    ):
        return "weak"
    if z["direct"] >= 2 and z["repeat_risk"] <= 0.35:
        return "replicated"
    if (
        z["stable"] == 2
        and z["anchor"] >= 14
        and z["min_depth"] >= 2
        and (
            z["risk"] <= 0.4
            or (z["risk"] <= 0.5 and z["delta"] <= 1 and z["common"] >= 2)
        )
    ):
        return "stable"
    if z["edits"] == 0 and (
        z["direct"] >= 2 or (z["min_depth"] >= 2 and z["anchor"] >= 14)
    ):
        return "review"
    return "weak"


def eligible(z):
    return z["shared"] >= 2 and z["exact"] == 1 and z["hit"] == 1


def noncompeting(rows, spacers):
    families = {}
    for z in rows:
        families.setdefault(z["sequence"], set()).add((z["repeat"], z["proposed"]))
    check(len(families) <= MAX_ADDITIONS, "Too many qualifying proposals")
    words = set(families)
    blocked = {s for s, rs in families.items() if len(rs) > 1}
    if not words:
        return set()
    budget = 0
    others = sorted(words | spacers)
    for s in sorted(words):
        for t in others:
            if t == s:
                continue
            budget += 1
            if budget > 5000000:
                raise ValueError("Too many competing sequences")
            if near(s, t) or tips(s) == tips(t):
                blocked.add(s)
                break
    return words - blocked


def decide(repeats, spacers, members, rows, cuts, groups):
    evidence = []
    for z in candidates(repeats, spacers, members, rows, cuts, groups):
        for k in ("repeat_risk", "family_risk", "diversity"):
            check(math.isfinite(z[k]) and 0 <= z[k] <= 1, "Invalid candidate score")
        check(z["length"] <= 50 and z["length"] >= 23, "Unexpected 7.9 length")
        check(
            min(
                z[k]
                for k in (
                    "edits",
                    "fragments",
                    "direct",
                    "offsets",
                    "min_depth",
                    "anchor",
                )
            )
            >= 0,
            "Negative count",
        )
        basis = branch(z)
        if "N" in z["sequence"] + z["repeat"] + z["proposed"]:
            basis = "weak"
        z.update(basis=basis, corroborated=int(eligible(z)))
        evidence.append(z)
    possible = [
        z
        for z in evidence
        if z["corroborated"] and z["basis"] in ("replicated", "stable")
    ]
    added = noncompeting(possible, spacers)
    review = noncompeting(
        [
            z
            for z in evidence
            if z["corroborated"]
            and z["basis"] == "review"
            and z["sequence"] not in added
        ],
        spacers | added,
    )
    for z in evidence:
        code = "insufficient"
        if z["corroborated"] and z["basis"] in ("replicated", "stable"):
            code = "add" if z["sequence"] in added else "competition"
        elif z["corroborated"] and z["basis"] == "review" and z["sequence"] in review:
            code = "review"
        z["decision"] = code
    return added, review, evidence


def table(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def fasta(path):
    lines = path.read_text().splitlines()
    result = set()
    for title, s in zip(lines[::2], lines[1::2], strict=True):
        check(
            title.startswith(">") and canon(s) == s and s not in result,
            "Malformed inventory",
        )
        result.add(s)
    return result


def run(a):
    d77, d78, d79, out = a.result77, a.result78, a.result79, a.output
    check(
        not out.exists() or not any(out.iterdir()), "Choose a new or empty destination"
    )
    check(
        sha(Path(__file__).with_name("context82.py")) == CONTEXT,
        "Unexpected context module",
    )
    pins = {}

    def track(p, h=None):
        d = sha(p)
        check(h is None or h == d, "Digest mismatch " + str(p))
        pins[p] = d
        return p

    def load(p, h=None):
        return json.loads(track(p, h).read_text())

    current = load(d79 / "zuck79.json")
    check(
        current["version"] == "7.9-research"
        and current["package"] == PACKAGE
        and current["policy"]["approved"]
        and current["policy"]["rule"]["min_anchor"] == 19,
        "Expected approved Zuck 7.9",
    )
    prev = load(d78 / "zuck78.json", current["baseline_sha256"])
    check(
        prev["version"] == "7.8-research-r2"
        and prev["default"] == "linked"
        and prev["inputs"] == current["inputs"],
        "Wrong 7.8 baseline",
    )

    def reads(receipt):
        return [v["sha256"] for v in receipt["inputs"]]

    native = load(d77 / "zuck77.json", prev["baseline_sha256"])
    for sub, name in [("v76", "zuck76.json"), ("v76/v75", "zuck75.json")]:
        check(reads(native) == reads(current), "Different library")
        native = load(d77 / sub / name, native["baseline_sha256"])
    check(reads(native) == reads(current), "Different native inputs")
    memberships = table(
        track(d77 / "v76/v75/members.tsv", native["outputs"]["members.tsv"])
    )
    for name in ("spacers.fasta", "repeats.fasta", "boundaries.tsv", "candidates.tsv"):
        track(d79 / name, current["outputs"][name])
    rows = table(d79 / "candidates.tsv")
    cuts = table(d79 / "boundaries.tsv")
    spacers = fasta(d79 / "spacers.fasta")
    repeats = fasta(d79 / "repeats.fasta")
    check(
        all(
            z["decision"] == "review"
            or z["decision"] == "add"
            and z["sequence"] in spacers
            for z in rows
        ),
        "Candidate drift",
    )
    info = dict(
        version=VERSION,
        code=sha(Path(__file__)),
        context=CONTEXT,
        inputs=current["inputs"],
        limited=bool(current["limit"] or prev["limit"]),
    )
    if a.crass_xml is not None:
        check(not a.input_files, "Read files are for --crass only")
        data = xml_groups(track(a.crass_xml))
        info.update(mode="xml", report_sha256=pins[a.crass_xml])
    elif a.crass is not None:
        check(
            a.input_files and len(current["inputs"]) == 2,
            "Supply the original paired reads",
        )
        for p, b in zip(a.input_files, current["inputs"], strict=True):
            track(p, b["sha256"])
        executable = track(a.crass.resolve(strict=True))
        with tempfile.TemporaryDirectory() as work:
            folder = Path(work) / "crass"
            folder.mkdir()
            cmd = [
                executable,
                "-r",
                "-o",
                folder,
                *[p.resolve() for p in a.input_files],
            ]
            cp = subprocess.run(
                cmd,
                cwd=work,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                check=True,
            )
            files = list(folder.glob("*.crispr"))
            if not files and b"[crass_graphBuilder]: 0 CRISPRs found!" in cp.stdout:
                data = []
                receipt = None
            else:
                check(
                    files == [folder / "crass.crispr"],
                    "Missing or ambiguous CRASS result",
                )
                data = xml_groups(files[0])
                receipt = sha(files[0])
            info.update(
                mode="same_reads",
                report_sha256=receipt,
                binary=pins[executable],
                log_sha256=hashlib.sha256(cp.stdout).hexdigest(),
            )
    else:
        check(not a.input_files, "Read files are for --crass only")
        data = []
        info.update(mode="pass_through")
    if info["limited"]:
        added, review, evidence = set(), set(), []
    else:
        added, review, evidence = decide(
            repeats, spacers, memberships, rows, cuts, data
        )
    check(all(sha(p) == h for p, h in pins.items()), "Input drift")
    check(not (added & review or (added | review) & spacers), "Inventory conflict")
    out.mkdir(exist_ok=True, parents=True)
    outputs = {}
    for name, words in (("spacers", added), ("additions", added), ("review", review)):
        path = out / (name + ".fasta")
        with path.open("xb") as dest:
            if name == "spacers":
                with (d79 / "spacers.fasta").open("rb") as src:
                    shutil.copyfileobj(src, dest)
            for i, s in enumerate(sorted(words), 1):
                prefix = "review" if name == "review" else "bridge"
                dest.write(f">{prefix}_{i}\n{s}\n".encode())
        outputs[path.name] = sha(path)
    check(fasta(out / "spacers.fasta") == spacers | added, "FASTA mismatch")
    with (out / "decisions.tsv").open("x", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=list(evidence[0]) if evidence else ["sequence", "decision"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(evidence)
    outputs["decisions.tsv"] = sha(out / "decisions.tsv")
    info.update(
        files={str(p.resolve()): h for p, h in pins.items()},
        groups=len(data),
        group_digest=hashlib.sha256(json.dumps(normalize(data)).encode()).hexdigest(),
        original=len(spacers),
        added=len(added),
        review=len(review),
        outputs=outputs,
    )
    with (out / "bridge.json").open("x") as f:
        json.dump(info, f, sort_keys=True, allow_nan=False, indent=2)
    return info


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("result77", "result78", "result79", "output"):
        p.add_argument("--" + k, type=Path, required=True)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--crass-xml", type=Path)
    mode.add_argument("--crass", type=Path)
    mode.add_argument("--pass-through", action="store_true")
    p.add_argument("--input-files", type=Path, nargs=2)
    print(json.dumps(run(p.parse_args()), sort_keys=True))
