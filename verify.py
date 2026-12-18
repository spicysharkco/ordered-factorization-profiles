"""Replay the main finite claims using Python 3.10 or later."""

import json
import subprocess
import sys
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory

ANC = Path(__file__).resolve().parent / "paper" / "anc"

# Each row gives the common weight and the two patterns printed in the paper.
SMALL_WITNESSES = (
    (4, (1, 3), (2, 2)),
    (11, (1, 5, 5), (2, 2, 7)),
    (39, (1, 4, 5, 6, 23), (2, 2, 3, 13, 19)),
    (121, (7, 7, 20, 33, 54), (6, 9, 16, 43, 47)),
)


def partitions(total, largest):
    """Yield each partition once by choosing its parts in decreasing order."""
    if total == 0:
        yield ()
        return
    for part in range(min(total, largest), 0, -1):
        for rest in partitions(total - part, part):
            yield (part, *rest)


def signature(pattern, depth):
    return (len(pattern), *(prod(e + j for e in pattern) for j in range(1, depth)))


def verify_small_witnesses():
    for depth, (weight, left, right) in enumerate(SMALL_WITNESSES, 1):
        if (
            min(*left, *right) <= 0
            or sorted(left) == sorted(right)
            or sum(left) != weight
            or sum(right) != weight
            or signature(left, depth) != signature(right, depth)
        ):
            raise ValueError(f"Invalid explicit collision at depth {depth}")
        if depth <= 3:
            for smaller_weight in range(1, weight):
                seen = set()
                for pattern in partitions(smaller_weight, smaller_weight):
                    record = signature(pattern, depth)
                    if record in seen:
                        raise ValueError(
                            f"Unexpected collision at depth {depth}, weight {smaller_weight}"
                        )
                    seen.add(record)


def run_check(label, *args):
    print(f"Checking {label} ...", flush=True)
    result = subprocess.run(
        [sys.executable, "-I", "-B", *args],
        cwd=ANC,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=False,
    )
    if result.returncode:
        if result.stdout:
            print(result.stdout, end="", file=sys.stderr)
        raise ValueError(f"{args[0]} exited with status {result.returncode}")
    return result.stdout


def main():
    integrity = json.loads(run_check("archive integrity and transcription", "replay.py"))
    if integrity["status"] != "PASS":
        raise ValueError("Archive integrity check failed")
    if integrity["missing_current_branch_pieces"] != {"6": 0, "7": 0}:
        raise ValueError("The complete depth-6 and depth-7 certificates are required")

    print("Checking explicit collisions and the minima through depth 3 ...", flush=True)
    verify_small_witnesses()
    run_check("the four upper witnesses at depths 5 to 8", "code/verify_finite_witnesses.py")

    with TemporaryDirectory() as scratch:
        regenerated = Path(scratch) / "scalar_cells.json"
        run_check("the 200 scalar cells", "code/verify_scalar_cells.py", "--out", str(regenerated))
        if regenerated.read_bytes() != (ANC / "scalar_cells.json").read_bytes():
            raise ValueError("Regenerated scalar cells differ from the archived certificate")

    run_check(
        "the 138-row finite chain for the effective cubic bound",
        "code/cubic_finite_chain.py",
        "verify",
        "cubic_chain_m187081.json",
    )
    for depth, cutoff, certificate in (
        (4, 120, "certificates/c4_T120.json"),
        (5, 789, "certificates/c5_T789.json.gz"),
    ):
        run_check(
            f"the depth-{depth} lower bound",
            "verify_collision_cert.py",
            "-m",
            str(depth),
            "-T",
            str(cutoff),
            certificate,
        )
    for depth, certificate in (
        (6, "certificates/c6_T2250_branch.json"),
        (7, "certificates/c7_T5025_branch.json"),
    ):
        run_check(f"the depth-{depth} lower bound", "verify_branch_cert.py", certificate)

    print("PASS. Archive integrity and the main finite certificates verified.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError) as error:
        print(f"FAIL. {error}", file=sys.stderr)
        raise SystemExit(1)
