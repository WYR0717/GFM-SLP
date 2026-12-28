# -*- coding: utf-8 -*-
"""Run all peer-review principle-verification checks in sequence."""

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCRIPTS = [
    ROOT / 'src' / 'verify_slp_theory.py',
    ROOT / 'src' / 'verify_discrete_recurrence.py',
    ROOT / 'src' / 'verify_limiter_allocation.py',
]


def main():
    for script in SCRIPTS:
        res = subprocess.run([sys.executable, str(script)], check=False)
        if res.returncode != 0:
            sys.exit(res.returncode)
    print('\n[OK] All peer-review principle verification scripts completed without error.')


if __name__ == '__main__':
    main()
