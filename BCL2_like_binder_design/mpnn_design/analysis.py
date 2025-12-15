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

def find_files(folder, _filter):
    """
    Return a sorted list of files in `folder` matching the glob `_filter`.

    Args:
        folder (str): Directory to search in.
        _filter (str): Glob-style filter (e.g., '*.pdb').

    Returns:
        list[str]: Sorted list of matching filenames (not absolute paths).

    Side effects:
        Changes the current working directory temporarily while listing files.

    Errors:
        Propagates OSError if the directory cannot be accessed.
    """
    mycwd = os.getcwd()
    filelist = []  # list of raw files to process
    os.chdir(folder)
    print(os.getcwd())
    for file in glob.glob(_filter):
        filelist.append(file)  # add pdb files to the list
    filelist.sort()
    os.chdir(mycwd)
    return filelist

def get_rmsd(fixed,design):
    """
    Compute RMSD between two structures by aligning CA atoms of chain 'A'.

    Args:
        fixed (str): Path to the reference PDB.
        design (str): Path to the designed PDB to compare.

    Returns:
        float: The RMSD value after superposition.

    Side effects:
        Prints file paths and intermediate residue objects to stdout.

    Errors:
        Raises parsing errors from Bio.PDB if PDBs are invalid. If chains have
        mismatched lengths this may raise an IndexError or produce incorrect results.
    """
    print(fixed)
    print(design)
    fixed = Bio.PDB.PDBParser().get_structure(id='a',file=fixed)
    design = Bio.PDB.PDBParser().get_structure(id='b',file=design)


    fixed_atoms = []
    designed_atoms = []
    fixed_chain = fixed[0]['A']
    for fixed_res in fixed_chain:
        print(fixed_res)
        fixed_atoms.append(fixed_res['CA'])

    designed_chain = design[0]['A']
    for designed_res in designed_chain:
        print(designed_res)
        designed_atoms.append(designed_res['CA'])

    super_imposer = Bio.PDB.Superimposer()
    super_imposer.set_atoms(fixed_atoms, designed_atoms)
    return super_imposer.rms

def get_rmsd_motif(fixed,design,start,end):
    """
    Compute RMSD over a motif region (start..end) using CA atoms.

    Args:
        fixed (str): Path to reference PDB.
        design (str): Path to design PDB.
        start (int): Start index (0-based) of motif in chain.
        end (int): End index (exclusive) of motif in chain.

    Returns:
        float: RMSD value for the motif region.

    Errors:
        May raise parsing errors or IndexError if indices are out of range.
    """
    fixed = Bio.PDB.PDBParser().get_structure(id='a',file=fixed)
    design = Bio.PDB.PDBParser().get_structure(id='b',file=design)

    fixed_atoms = []
    designed_atoms = []
    fixed_chain = fixed[0]['A']
    for i in range(start+1,end+1):
        fixed_res = fixed_chain[i]
        fixed_atoms.append(fixed_res['CA'])

    designed_chain = design[0]['A']
    for i in range(start+1,end+1):
        design_res = designed_chain[i]
        designed_atoms.append(design_res['CA'])

    super_imposer = Bio.PDB.Superimposer()
    super_imposer.set_atoms(fixed_atoms, designed_atoms)
    return super_imposer.rms

def analyse_alphafold(folder_name,motif,ref_structure):
    """
    Analyse AlphaFold output folder and compute summary metrics.

    Args:
        folder_name (str): Directory containing AlphaFold outputs and the matching .a3m file.
        motif (str): Motif pattern used to locate the motif within the predicted sequence.
        ref_structure (str): Path to a reference PDB to compute RMSD vs predicted models.

    Returns:
        list: [average_pLDDT_best_model,
               average_pLDDT_all_models,
               average_pLDDT_motif_best_model,
               average_pLDDT_motif_all_models,
               average_pAE_best_model,
               average_pAE_all_models,
               average_pAE_motif_best_model,
               average_pAE_motif_all_models,
               rmsd_best_model,
               average_rmsd_all_models,
               rmsd_motif_best_model,
               rmsd_motif_all_models,
               chainseq]

    Side effects:
        Changes working directory into `folder_name`.

    Errors:
        Propagates I/O and parsing errors if required files are missing or malformed.
    """
    os.chdir(folder_name)

    tag = folder_name.split('/')[-1]
    msa_file=open(tag+'.a3m','r')
    lines=msa_file.readlines()
    header=lines.pop(0)
    numbers = header[1:-1].split("\t")
    AA = numbers[0].split(',')
    length = int(AA[0])
    chainseq = lines[1][:length]

    match = re.search(motif,chainseq)
    start_motif = chainseq.find(match.group(0))
    length_motif = len(motif)

    average_pLDDT_models = []
    average_pAE_models = []
    average_pLDDT_motif = []
    average_pAE_motif = []
    rmsd = []
    rmsd_motif = []
    ptm = []
    iptm =[]


    for i in range(1,6):
        datafile = glob.glob('*rank_00'+str(i) + '*.json')
        df = pd.read_json(datafile[0])

        pLDDT_A = df.iloc[0:length,0]
        average_pLDDT_models.append(np.mean(pLDDT_A))
        pLDDT_motif = pLDDT_A.iloc[start_motif:start_motif+length_motif]
        average_pLDDT_motif.append(np.mean(pLDDT_motif))

        pAE_A = df.iloc[0:length,2]
        average_pAE_residue = []
        if pAE_A.shape[0] == length:
            for k in range(0,len(pAE_A)):
                average_pAE_residue.append(np.mean(pAE_A.iloc[k][:]))
        else:
            for k in range(0,len(pAE_A)):
                average_pAE_residue.append(np.mean(pAE_A.iloc[k][length:]))
        average_pAE_motif.append(np.mean(average_pAE_residue[start_motif:start_motif+length_motif]))
        average_pAE_models.append(np.mean(average_pAE_residue))
        ptm.append(df.iloc[0, 3])
        if 'iptm' in df.columns:
            iptm.append(df.iloc[0, 4])
        else:
            iptm.append(0.0)    

        model_pdb_file = glob.glob('*rank_00'+str(i)+'*.pdb')
        rmsd.append(get_rmsd(ref_structure,model_pdb_file[0]))
        rmsd_motif.append(get_rmsd_motif(ref_structure,model_pdb_file[0],start_motif,start_motif+length_motif))

    average_pLDDT_best_model = average_pLDDT_models[0]
    average_pLDDT_all_models = np.mean(average_pLDDT_models)
    average_pLDDT_motif_best_model = average_pLDDT_motif[0]
    average_pLDDT_motif_all_models = np.mean(average_pLDDT_motif)

    average_pAE_best_model = average_pAE_models[0]
    average_pAE_all_models = np.mean(average_pAE_models)
    average_pAE_motif_best_model = average_pAE_motif[0]
    average_pAE_motif_all_models = np.mean(average_pAE_motif)
    average_ptm = np.mean(ptm)
    average_iptm = np.mean(iptm)
    best_ptm = ptm[0]
    best_iptm = iptm[0]


    rmsd_best_model = rmsd[0]
    average_rmsd_all_models = np.mean(rmsd)
    rmsd_motif_best_model = rmsd_motif[0]
    rmsd_motif_all_models = np.mean(rmsd_motif)
    return [average_pLDDT_best_model,average_pLDDT_all_models,average_pLDDT_motif_best_model,average_pLDDT_motif_all_models,average_pAE_best_model,average_pAE_all_models,average_pAE_motif_best_model,average_pAE_motif_all_models,rmsd_best_model,average_rmsd_all_models,rmsd_motif_best_model,rmsd_motif_all_models, average_ptm, average_iptm, best_ptm, best_iptm, chainseq]

def analyse_alphafold_no_motif(folder_name,ref_structure):
    """
    Analyse AlphaFold output folder and compute summary metrics.

    Args:
        folder_name (str): Directory containing AlphaFold outputs and the matching .a3m file.
        motif (str): Motif pattern used to locate the motif within the predicted sequence.
        ref_structure (str): Path to a reference PDB to compute RMSD vs predicted models.

    Returns:
        list: [average_pLDDT_best_model,
               average_pLDDT_all_models,
               average_pAE_best_model,
               average_pAE_all_models,
               rmsd_best_model,
               average_rmsd_all_models,
               chainseq]

    Side effects:
        Changes working directory into `folder_name`.

    Errors:
        Propagates I/O and parsing errors if required files are missing or malformed.
    """
    os.chdir(folder_name)

    tag = folder_name.split('/')[-1]
    msa_file=open(tag+'.a3m','r')
    lines=msa_file.readlines()
    header=lines.pop(0)
    numbers = header[1:-1].split("\t")
    AA = numbers[0].split(',')
    length = int(AA[0])
    chainseq = lines[1][:length]


    average_pLDDT_models = []
    average_pAE_models = []
    rmsd = []
    ptm = []
    iptm =[]


    for i in range(1,6):
        datafile = glob.glob('*rank_00'+str(i) + '*.json')
        df = pd.read_json(datafile[0])

        pLDDT_A = df.iloc[0:length,0]
        average_pLDDT_models.append(np.mean(pLDDT_A))
    

        pAE_A = df.iloc[0:length,2]
        average_pAE_residue = []
        if pAE_A.shape[0] == length:
            for k in range(0,len(pAE_A)):
                average_pAE_residue.append(np.mean(pAE_A.iloc[k][:]))
        else:
            for k in range(0,len(pAE_A)):
                average_pAE_residue.append(np.mean(pAE_A.iloc[k][length:]))
        average_pAE_models.append(np.mean(average_pAE_residue))
        ptm.append(df.iloc[0, 3])
        if 'iptm' in df.columns:
            iptm.append(df.iloc[0, 4])
        else:
            iptm.append(0.0)    

        model_pdb_file = glob.glob('*rank_00'+str(i)+'*.pdb')
        rmsd.append(get_rmsd(ref_structure,model_pdb_file[0]))

    average_pLDDT_best_model = average_pLDDT_models[0]
    average_pLDDT_all_models = np.mean(average_pLDDT_models)

    average_pAE_best_model = average_pAE_models[0]
    average_pAE_all_models = np.mean(average_pAE_models)
    average_ptm = np.mean(ptm)
    average_iptm = np.mean(iptm)
    best_ptm = ptm[0]
    best_iptm = iptm[0]


    rmsd_best_model = rmsd[0]
    average_rmsd_all_models = np.mean(rmsd)
    return [average_pLDDT_best_model,average_pLDDT_all_models,average_pAE_best_model,average_pAE_all_models,rmsd_best_model,average_rmsd_all_models, average_ptm, average_iptm, best_ptm, best_iptm, chainseq]




def analyse_rosetta_score(score_file):
    """
    Parse a rosetta score JSON/CSV file and extract three numeric metrics.

    Args:
        score_file (str): Path to the score file (CSV-formatted single-line expected).

    Returns:
        list: [total_score (float), dG_seperated (float), shape_comp (float)].

    Errors:
        May raise IOError if file missing, ValueError if parsing fails.
    """
    file = open(score_file,'r')
    lines = file.readlines()
    columns = lines[0].split(',')
    total_score = float(columns[-2].split(':')[1][:-1])
    dG_seperated = float(columns[5].split(':')[1])
    shape_comp = float(columns[-8].split(':')[1])
    file.close()

    return [total_score,dG_seperated,shape_comp]