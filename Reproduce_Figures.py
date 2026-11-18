#!/usr/bin/env python3
"""Render all eight figures from saved values; see figures/README.md."""
from pathlib import Path
import runpy

if __name__ == '__main__':
    runpy.run_path(str(Path(__file__).resolve().parent / 'figures' / 'reproduce_figures.py'), run_name='__main__')
