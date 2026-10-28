import sys,runpy
from pathlib import Path
import pilot_core as p
p.R=Path('/data/zyfeng/State/results/sle_external_validation_20260831/scanvi_state_100k_20261008')
if sys.argv[1]=='predict':p.predict()
else:
    # Reuse metadata-only sensitivity implementation with the new output root.
    sys.modules['pilot']=p
    runpy.run_path('/data/zyfeng/State/Script/scanvi_state_pilot/sensitivity.py',run_name='__main__')
