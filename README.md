# SIMP Control Center

A desktop app for running and comparing seagrass, macroalgae and phytoplankton simulations.

## Windows

1. Install 64-bit Python 3.13 with Tcl/Tk and the Python launcher.
2. [Download SIMP](https://github.com/matteo-mvh/SIMP-Control-Center/archive/refs/heads/main.zip) and extract the ZIP into a writable folder.
3. Double-click **Start_SIMPCenter.bat**. The first launch needs internet access to install dependencies and runs a short installation test.

The worker starts automatically. Each installation creates its own job database.

[Adding an analysis](docs/ADDING_AN_ANALYSIS.md)

## Thesis analyses

The nine analysis entry points in Appendix B.1 are listed below.

- `scripts/basin/run.py`
- `scripts/basin_scan/run.py`
- `scripts/continuation_1d/run.py`
- `scripts/continuation_2d/run.py`
- `scripts/seagrass_environment/run.py`
- `scripts/seagrass_grazing/run.py`
- `scripts/seagrass_interactions/run.py`
- `scripts/sensitivity/run.py`
- `scripts/timeseries/run.py`

Use the restoration mode in Basin of attraction for the harvest and planting trials. Use the nitrogen mode in Basin of attraction scan for basin fractions and critical planting maps. Run archives and the thesis document are excluded.

Tested with Python 3.13.1 on Windows. For reproducible research, record the Git commit, analysis settings and random seed. Dependencies are pinned in requirements.txt.
