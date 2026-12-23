from pathlib import Path
for _folder in ("statistics", "data", "figures/PDF", "figures/PNG", "figures/TIFF_600dpi"):
    (Path(__file__).resolve().parents[1] / _folder).mkdir(parents=True, exist_ok=True)

import subprocess,sys
r=Path(__file__).resolve().parent
for name in ["analyze_samstein.py","analyze_MSI_sensitivity.py","analyze_chord.py","baseline_summary.py","make_figures.py"]:
 subprocess.run([sys.executable,str(r/name)],check=True)
