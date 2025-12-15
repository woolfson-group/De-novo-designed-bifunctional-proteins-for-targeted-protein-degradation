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
import budeff

def read_sequences(input_csv):
    """
    Read a CSV of sequences into a pandas DataFrame.

    Args:
        input_csv (str): Path to a CSV file produced by this pipeline (expects header).

    Returns:
        pandas.DataFrame: The parsed CSV content.

    Side effects:
        Prints the DataFrame to stdout.

    Errors:
        Raises the same exceptions as `pandas.read_csv` if the file cannot be read.
    """
    sequences = pd.read_csv(input_csv)
    print(sequences)
    return sequences

def create_sequences(id,structure,motives,target,output_folder,second_core='',second_core_true=False):
    """
    Generate sequence variants by inserting motifs into a target/core sequence and
    write them to `sequences.csv` in `output_folder`.

    Args:
        id (str): Base identifier used for written rows (will be suffixed with an index).
        structure (str): Path to a PDB file used to take backbone / default residues.
        motives (list[str]): List of motif strings (use '.' for wildcard positions).
        target (str): Core target string (use '.' where motif can insert residues).
        output_folder (str): Directory to write `sequences.csv` into.
        second_core (str, optional): Secondary core to fill wildcard positions when enabled.
        second_core_true (bool, optional): If True, use `second_core` to replace '.' in target.

    Returns:
        None

    Side effects:
        Creates or overwrites `{output_folder}/sequences.csv`.

    Errors:
        May raise file I/O errors when writing the CSV or parsing the input PDB via ampal.
    """

    starting_positions_motives = []
    assembly = ampal.load_pdb(structure)
    sequence_assembly = assembly.sequences[0]
    for motif in motives:
        starting_positions = []
        for i in range(len(target)):
            stop = False
            for j in range(len(motif)):
                if i+j < len(target) and stop == False:
                    if motif[j] != '.' and target[i+j] == '.':
                        if j == len(motif)-1:
                            starting_positions.append(i)
                    elif motif[j] != '.' and target[i+j] != '.':
                        stop = True
        starting_positions_motives.append(starting_positions)

    new_motives = []
    core_motives = []

    for k in range(len(starting_positions_motives)):
        for i in range(len(starting_positions_motives[k])):
            start = starting_positions_motives[k][i]
            end = start + len(motives[k])
            sequence = ''
            for j in range(len(target)):
                if j < start:
                    if second_core_true == True and target[j] == '.':
                        sequence = sequence + second_core[j]
                    else:
                        sequence = sequence + target[j]
                elif start <= j < end:
                    if motives[k][j-start] == '.':
                        sequence = sequence + target[j]
                    else:
                        sequence = sequence + motives[k][j-start]
                else:
                    if second_core_true == True and target[j] == '.':
                        sequence = sequence + second_core[j]
                    else:
                        sequence = sequence + target[j]
            new_motives.append(sequence)
            core_motives.append(motives[k])

    sequences = []
    for i in range(len(new_motives)):
        sequence = ''
        for j in range(len(sequence_assembly)):
            if new_motives[i][j] != '.':
                sequence = sequence + new_motives[i][j]
            else:
                sequence = sequence + sequence_assembly[j]
        sequences.append(sequence)

    with open(output_folder + 'sequences.csv','w') as f:
        f.write('id,sequences,motives,motif\n')
        for i in range(len(sequences)):
            f.write(id + '-' + str(i) + ',' + sequences[i] + ',' + new_motives[i] + ','+ core_motives[i] +'\n')

def start_end_motif(sequence,motif):
    """
    Return start and end indices (0-based, end exclusive) of the first match of `motif` in `sequence`.

    Args:
        sequence (str): Sequence to search in.
        motif (str): Regular expression or substring to locate.

    Returns:
        tuple: (start_index, end_index)

    Errors:
        Raises `AttributeError` / `TypeError` if motif is not found (via `match.group`) -- caller should ensure motif is present.
    """
    match = re.search(motif,sequence)
    start = sequence.find(match.group(0))
    end = start + len(motif)
    return start,end

def super_impose(fixed,mobile,motif_fixed,motif_mobile,output_folder,multi=False,multi_number=0):
    """
    Superimpose `mobile` onto `fixed` using the CA atoms of the provided motifs, and
    write an aligned PDB into `output_folder/alligned/`.

    Args:
        fixed (str): Path to reference PDB with the fixed motif.
        mobile (str): Path to mobile PDB to be aligned.
        motif_fixed (str): Motif string that locates the motif in the fixed structure sequence.
        motif_mobile (str): Motif string that locates the motif in the mobile structure sequence.
        output_folder (str): Directory to write the aligned PDB into (subdirectory `alligned/`).
        multi (bool, optional): If True, the saved filename will include `multi_number`.
        multi_number (int, optional): Index to append when `multi` is True.

    Returns:
        None

    Side effects:
        Writes a PDB file and may create the `alligned/` directory.

    Errors:
        Raises parsing errors from Bio.PDB if files are malformed; will raise if motif matching fails elsewhere.
    """

    fixed_state = Bio.PDB.PDBParser().get_structure(id='a',file=fixed)
    mobile_state = Bio.PDB.PDBParser().get_structure(id='b',file=mobile)
    print(mobile.split('/')[-1])
    mobile_id = mobile.split('/')[-1]
    fixed_atoms = []
    mobile_atoms = []
    fixed_chain = fixed_state[0]['A']

    other_chains = []
    for i in fixed_state[0].get_chains():
        if i.id != 'A':
            other_chains.append(i)

    assembly = ampal.load_pdb(fixed)
    sequence = assembly.sequences
    start,end = start_end_motif(sequence[0],motif_fixed)

    for i in range(start+1,end+1):
        fixed_res = fixed_chain[i]
        fixed_atoms.append(fixed_res['CA'])

    assembly = ampal.load_pdb(mobile)
    sequence = assembly.sequences
    start,end = start_end_motif(sequence[0],motif_mobile)

    mobile_chain = mobile_state[0]['A']
    for i in range(start+1,end+1):
        mobile_res = mobile_chain[i]
        mobile_atoms.append(mobile_res['CA'])

    super_imposer = Bio.PDB.Superimposer()
    super_imposer.set_atoms(fixed_atoms, mobile_atoms)
    super_imposer.apply(mobile_state)
    other_chains.append(mobile_chain)

    alligned = Bio.PDB.Structure.Structure('1')
    alligned_model = Bio.PDB.Model.Model('1')
    alligned.add(alligned_model)

    for chain in other_chains:
        chain.detach_parent()
        alligned_model.add(chain)

    io = Bio.PDB.PDBIO()
    io.set_structure(alligned)

    output_folder_alligned = output_folder + 'alligned/'
    if os.path.exists(output_folder_alligned) != True:
        subprocess.run(['mkdir', output_folder_alligned])
    if multi==True:
        io.save(output_folder_alligned + mobile_id[:-4]+'_'+str(multi_number)+'_alligned.pdb')
    else:
        io.save(output_folder_alligned + mobile_id[:-4]+'_alligned.pdb')

def get_buff_total_energy(ampal_object):
    """
    Wrapper returning the total internal energy computed by `budeff` for an ampal object.

    Args:
        ampal_object: An ampal assembly/structure instance.

    Returns:
        float: Total energy value from budeff.

    Errors:
        Propagates exceptions from `budeff.get_internal_energy` if computation fails.
    """
    return budeff.get_internal_energy(ampal_object).total_energy

def steric_clash_filter(input_pdb:str):
    """
    Heuristic steric clash filter using SCWRL side-chain packing and budeff energies.

    Args:
        input_pdb (str): Path to the PDB file to test (expects a multi-chain assembly).

    Returns:
        bool: True if the structure passes the steric/energy filter, False otherwise.

    Side effects:
        Calls SCWRL side-chain packing which may require external binaries and can be slow.

    Errors:
        Propagates exceptions from ampal or SCWRL if parsing/packing fails.
    """
    complex = ampal.pdb_parser.load_pdb(input_pdb)
    sequences = complex.sequences
    complex_new = pack_side_chains_scwrl(complex, sequences)
    binder_length = len(sequences[0])
    total_length = 0

    target_structure = ampal.assembly.Assembly()

    for i in range(len(sequences)):
        total_length = total_length + len(sequences[i])
        if i != 0:
            target_structure.append(complex_new[i])
    good = False

    if get_buff_total_energy(complex_new) / total_length < get_buff_total_energy(
        target_structure) / (total_length - binder_length):
        good  = True
    return good


def distance_filter(structure):
    """
    Identify residues in the design chain that are farther than ~6A from any other chain.

    Args:
        structure (str): Path to a PDB file (assembly) where chain 'A' is the design.

    Returns:
        str: A string of the same length as the design sequence where '.' marks residues
             close to other chains and letters indicate residues considered 'fixed' (kept).

    Errors:
        Propagates parsing errors from `ampal.load_pdb` if the file is invalid.
    """
    assembly = ampal.load_pdb(structure)
    design = assembly['A']
    sequence = assembly.sequences[0]
    fixed = ''
    i = 0
    for res in design:
        for atom in res:
            if atom.res_label == 'CA':
                alter = False
                for chain in assembly[1:]:
                    if alter == False and chain.is_within(6,atom):
                        alter = True
                if alter == False:
                    fixed = fixed + sequence[i]
                    i = i+1
                else:
                    fixed = fixed + '.'
                    i = i+1
    return(fixed)

def  fix_motif_distance(old_motif,fixed):
    """
    Replace wildcard positions ('.') in `old_motif` with residues from `fixed` where available.

    Args:
        old_motif (str): Original motif string using '.' for wildcard positions.
        fixed (str): String of same length with letters or '.' indicating fixed residues.

    Returns:
        str: New motif string with wildcards replaced by fixed residues where applicable.
    """
    new_motif = ''
    for i in range(len(old_motif)):
        if fixed[i] != '.' and old_motif[i] == '.':
            new_motif = new_motif + fixed[i]
        else:
            new_motif = new_motif + old_motif[i]
    return(new_motif)
