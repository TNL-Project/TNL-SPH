#! /usr/bin/env python3

import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

# Include globaly used postpro scripts
import os
import sys
sys.path.append('../../../src/tools')
#import plotTimeStep
#import plotEnergy
import groupResults


case_tag = "lidDrivenCavity2D_SHTC"
example_dir = Path(__file__).parent
results_dir = ( example_dir / "results" ).resolve()

# setup plot parameters
plt.rcParams.update({
  "text.usetex": True,
  "text.latex.preamble" : r"\usepackage{amsfonts}",
  "font.family": "Times",
  "font.serif" : "Times New Roman",
  "font.size"  : 24
})

if __name__ == "__main__":
    import argparse
    import os
    argparser = argparse.ArgumentParser(description="Dam break example postprocessing")
    argparser.add_argument("--with-paraview", default=False,
            help="perform postprocessing using paraview tools")
    argparser.add_argument("--config", default="sources/config.ini",
            help="path to the config file (relative to the path of this script)")

    # create folder for postprocessing results
    postproPath = r'./results/postprocessing'
    if not os.path.exists( postproPath ):
        os.makedirs( postproPath )

    # group results
    groupResults.make_data_series( example_dir )

    # Global postprocessing tools: plot time step log and energy
    #plotTimeStep.plot_time_step( results_dir )
    #plotEnergy.plot_not_normalized_energy( results_dir )
    #plotEnergy.plot_not_normalized_energy_snapshots( results_dir )
