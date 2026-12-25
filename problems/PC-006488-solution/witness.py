# SPDX-License-Identifier: Apache-2.0
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
from octupole import rows
np.savetxt("orientation.txt",np.stack([np.r_[mult,s,Y.ravel()] for h,i,mult,s,Z,G,m,Y,fits in rows()]),
           header="density rms Y_11 through Y_37, by rows")
