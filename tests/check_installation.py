"""Run from the repository root with python -m tests.check_installation."""
import os
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile


def main():
    with tempfile.TemporaryDirectory(prefix="simp-check-") as data:
        os.environ["SIMP_DISABLE_AUTOSTART"] = "1"
        os.environ["SIMP_DATA_DIR"] = data
        os.environ.pop("SIMP_SCRIPTS_DIR", None)
        from app.start_app import Application
        from app.core.discovery import discover
        from app.core.paths import ROOT, SCRIPTS
        from app.core.storage import Repository
        from model.shared_eqn import Parameters, solve_equilibria

        analyses = discover()
        if set(analyses) != set(['basin', 'basin_scan', 'continuation_1d', 'continuation_2d', 'seagrass_environment', 'seagrass_grazing', 'seagrass_interactions', 'sensitivity', 'timeseries']) or len(analyses) != len(list(SCRIPTS.glob("*/analysis.toml"))):
            raise RuntimeError(f"Incomplete analysis discovery: {list(analyses)}")
        for analysis in analyses.values():
            runpy.run_path(str(analysis.script), run_name="simp_import_check")
        if not solve_equilibria(Parameters()):
            raise RuntimeError("Default equilibrium calculation failed")
        print(f"Loaded {len(analyses)} analyses and solved default equilibria.")
        window = Application()
        window.withdraw()
        window.update_idletasks()
        window.destroy()
        repo = Repository()
        job = repo.create_job("Installation check", analyses["timeseries"],
                              {"duration": 2.0, "samples": 101})
        repo.enqueue([job["id"]])
        subprocess.run([sys.executable, "-m", "app.start_worker", "--once"],
                       cwd=ROOT, check=True, timeout=180)
        result = repo.get_job(job["id"])
        folder = Path(result["output_dir"])
        if result["status"] != "completed" or not list(folder.rglob("*.png")):
            log = folder / "stderr.log"
            raise RuntimeError(log.read_text(errors="replace") if log.exists() else str(result))
        print("GUI, fresh database, worker, integration and figure export passed.")


if __name__ == "__main__":
    main()
