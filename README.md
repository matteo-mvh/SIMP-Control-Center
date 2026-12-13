# SIMP Control Center

A desktop app for running and comparing seagrass, macroalgae and phytoplankton simulations.

## Windows

1. Install 64-bit Python 3.13 with Tcl/Tk and the Python launcher.
2. [Download SIMP](https://github.com/matteo-mvh/SIMP-Control-Center/archive/refs/heads/main.zip) and extract the ZIP into a writable folder.
3. Double-click **Start_SIMPCenter.bat**. The first launch needs internet access to install dependencies and runs a short installation test.

The worker starts automatically. Each installation creates its own job database.

[Adding an analysis](docs/ADDING_AN_ANALYSIS.md)

Tested with Python 3.13.1 on Windows. For reproducible research, record the Git commit, analysis settings and random seed. Dependencies are pinned in requirements.txt.
