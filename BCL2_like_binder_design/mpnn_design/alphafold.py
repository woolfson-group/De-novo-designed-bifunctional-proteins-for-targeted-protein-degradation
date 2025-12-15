import ampal
import json
import subprocess
import numpy as np
import Bio.PDB
from Bio.PDB.StructureBuilder import StructureBuilder
from isambard.modelling.scwrl import pack_side_chains_scwrl
import os
import glob
import pandas as pd
import re

GPU = '1'

def move_AlphaFold(folder,name):
    """
    Move files that start with `name` into a subdirectory `folder/name/`.

    Args:
        folder (str): Directory containing AlphaFold outputs.
        name (str): Prefix name whose matching files will be moved into the created subdirectory.

    Side effects:
        Creates a directory `folder/name` and moves files into it using shell `mv`.

    Errors:
        Propagates OSError/subprocess errors if folder creation or moves fail.
    """
    os.chdir(folder)
    subprocess.run(['mkdir',name])
    for file in glob.glob(name+'*'):
        if os.path.isfile(file):
            subprocess.run(['mv',file,name])

def run_colabfold(ids:str, seqs:str, out_dir:str, CSV="sequences.csv"):
    """
    Create a one-entry CSV for ColabFold and run `colabfold_batch` for a single sequence.

    Args:
        ids (str): Identifier for the sequence (will appear in the CSV).
        seqs (str): The amino acid sequence string.
        out_dir (str): Output directory where CSV and ColabFold outputs will be written.
        CSV (str): Filename for the temporary CSV (default 'sequences.csv').

    Side effects:
        Writes a CSV and calls the `colabfold_batch` binary via subprocess.
    """
    with open(f"{out_dir}{CSV}",'w') as f:
        f.write('id,sequence\n')
        f.write(f"{ids},{seqs}\n")
    opts=['CUDA_VISIBLE_DEVICES='+GPU,'colabfold_batch',"--msa-mode",'single_sequence','--num-recycle','3','--model-type', 'alphafold2_multimer_v3',f"{out_dir}{CSV}", out_dir]
    colabfold = " ".join(opts)
    subprocess.run(colabfold, shell=True)

def run_colabfold_complex(id:str, seq:str, msa:str, out_dir:str):
    """
    Build a combined .a3m for a two-chain (design + target) complex using an existing msa file
    and run ColabFold on the combined alignment.

    Args:
        id (str): Identifier used to name the combined .a3m file.
        seq (str): Design sequence string.
        msa (str): Path to an existing .a3m file for the target chain.
        out_dir (str): Directory to write the combined .a3m and run colabfold outputs.

    Side effects:
        Writes `{out_dir}/Combined_msa_{id}.a3m` and invokes `colabfold_batch`.
    """
    msa_file=open(msa,'r')
    lines=msa_file.readlines()
    header=lines.pop(0)
    target_sequence = lines[1]
    numbers = header[1:-1].split("\t")
    number_of_AA = numbers[0]
    number_of_chains = numbers[1]

    with open(out_dir+'Combined_msa_'+id+'.a3m','w') as f:
        f.write('#'+str(len(seq))+','+number_of_AA+'\t1,'+number_of_chains+'\n')
        f.write('>101\t102\n'+seq+target_sequence)
        f.write('>101\n'+seq+'-'*int(number_of_AA)+'\n')
        f.write('>102\n'+'-'*len(seq)+target_sequence)
        i=0
        for line in lines[2:]:
            if i%2 == 0:
                f.write(line)
            else:
                f.write('-'*len(seq)+line)
            i=i+1

    opts=['CUDA_VISIBLE_DEVICES='+GPU,'colabfold_batch','--num-recycle','3','--model-type', 'alphafold2_multimer_v3',out_dir+'Combined_msa_'+id+'.a3m', out_dir]
    colabfold = " ".join(opts)
    subprocess.run(colabfold, shell=True)
