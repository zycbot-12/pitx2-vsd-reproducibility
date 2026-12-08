"""Regenerate and verify the main and supplementary figure data."""

import argparse
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, default=ROOT / "results")
    output = parser.parse_args().out_dir.resolve()
    steps = (
        ("A-B", "panels_ab", "reproduce.py", ("--check", "--output")),
        ("C", "panel_c", "reproduce.py", ("--verify", "--out-dir")),
        ("D-G", "panels_dg", "alphagenome_scores.py", ("--out-dir",)),
        ("H-I and supplement", "panels_hi", "reproduce.py", ("--mode", "offline", "--out")),
    )
    protected = ("data", "expected", *(folder for _, folder, _, _ in steps))
    if output == ROOT or any(output.is_relative_to(ROOT / folder) for folder in protected):
        parser.error("Choose an output directory separate from the packaged inputs and code.")
    for label, folder, script, flags in steps:
        print(f"\nReproducing panels {label}", flush=True)
        subprocess.run(
            [sys.executable, "-B", str(ROOT / folder / script), *flags, str(output / folder)],
            cwd=ROOT, check=True,
        )
    print(f"\nVerified figure data written to {output}")


if __name__ == "__main__":
    main()
