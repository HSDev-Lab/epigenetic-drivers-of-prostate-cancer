import os
from pathlib import Path

import numpy as np
import pandas as pd
from methylation_helpers import load_methylation_frequencies

data_root = Path(os.environ.get("MEVOTYPE_DATA_ROOT") or "data").expanduser().resolve()
mypath = data_root / "Atlas/Prostate_Immune"
onlyfiles = sorted(f.name for f in mypath.glob("*.beta") if f.is_file())
if not onlyfiles:
    raise FileNotFoundError("The private immune beta files are required.")

beta_files = load_methylation_frequencies([str(mypath / name) for name in onlyfiles], "beta")

betas = beta_files[:, :, 0] / beta_files[:, :, 1]

regions = pd.read_csv(data_root / "Atlas/markers.csv")



DMRS = []
for j in range(len(regions)):
    DMRS.append(np.mean(betas[range(regions.iloc[j]['startCpG'],regions.iloc[j]['endCpG']),],axis=0))

pd.DataFrame(data=DMRS,columns=onlyfiles).to_csv(data_root / "Atlas/DMRS_cellatlas_betavalues.csv")
