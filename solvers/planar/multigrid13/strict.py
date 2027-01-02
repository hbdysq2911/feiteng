"""Replay motion.py with a stronger absolute tolerance on the PCG correction.

Only the defect-PCG target changes. The true residual test stays at 2e-10.
Run in a fresh Python process with motion.py's arguments.
"""
import functools
import runpy
from pathlib import Path
import precision

if __name__ == '__main__':
    precision.solve=functools.partial(precision.solve,final=2.e-17)
    runpy.run_path(str(Path(__file__).with_name('motion.py')),run_name='__main__')
