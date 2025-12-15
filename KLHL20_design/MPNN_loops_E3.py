import mpnn_design.mpnn as mpnn
import mpnn_design.alphafold  as alphafold
import mpnn_design.analysis as analysis

import ampal
import json
import subprocess
import numpy as np
import Bio.PDB
from isambard.modelling.scwrl import pack_side_chains_scwrl
import os
import glob
import pandas as pd
import re
import budeff

input_folder = 'path/to/input/'
input_pdb = 'input_scapCC2_short.pdb'
output_folder = '/path/to/output_short/'
flex_chain='A'
#fixed_pos_hairpin_long = 'GARLAQLKQERAALKQRLAALDQEIAALEWQIQ.....PDLV......QLEQRLAALKQERAALEQRIAALDQEIAALEAG'
fixed_pos_hairpin = 'GARLAQLKQERAALKQRLAALDQEIAAL...I....PDLV...L...LAALKQERAALEQRIAALDQEIAALEAG'
relax_script = 'path/to/mpnn_design/relax.xml'
number_of_relax_rounds = 3
number_of_final_sequences = 5
mpnn_design_on = True

if __name__ == '__main__':
    sequence_final = mpnn.mpnn_relax(input_folder,'K',input_pdb,output_folder,flex_chain,fixed_pos_hairpin,number_of_relax_rounds,relax_script)
