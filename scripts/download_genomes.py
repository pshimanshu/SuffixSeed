#!/usr/bin/env python3
"""Python entry point for downloading or checking benchmark genome FASTAs."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path


def main() -> int:
    script = Path(__file__).with_name("download_genomes.sh")
    if not script.exists():
        print(f"missing helper script: {script}", file=sys.stderr)
        return 1
    return subprocess.call(["bash", str(script), *sys.argv[1:]])


if __name__ == "__main__":
    raise SystemExit(main())
