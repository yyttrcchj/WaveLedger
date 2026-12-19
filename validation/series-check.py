"""Build the two analytic models, freeze a plan, run tasks and test row controls."""
import os
from pathlib import Path
import sys

from check import series_demo

if "MULTIWFN_BINARY" not in os.environ:
    raise SystemExit("Set MULTIWFN_BINARY to a Multiwfn noGUI executable")
import json
print(json.dumps(series_demo(Path(sys.argv[1]).resolve()), indent=2))
