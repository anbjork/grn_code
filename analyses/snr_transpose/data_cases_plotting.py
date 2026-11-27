# Reuse the method performance plots from analyses/data_cases, rather than
# copying them. analyses/ is not a package, hence the path insert.
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'data_cases'))
from plot_results import plot_metrics  # noqa: E402,F401
