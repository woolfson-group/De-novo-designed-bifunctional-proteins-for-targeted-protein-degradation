import ampal
import json
import subprocess
from isambard.modelling.scwrl import pack_side_chains_scwrl
import os
import pandas as pd
import re

path_to_model_weights = 'path/to/protein_mpnn_weights/'

def motif_to_array(motif:str):
    """
    Convert a motif string with '.' wildcards into a 1-based index array of fixed positions.

    Args:
        motif (str): Motif string where '.' indicates wildcard positions.

    Returns:
        list[int]: 1-based indices of non-wildcard residues in the motif.
    """
    array = []
    for i in range(len(motif)):
        if motif[i] != '.':
            array.append(i+1)
    return array

def create_fix_positions(folder:str,input_pdb:str,flex_chain:str,motif:str):
    pdb = {}
    chains = {}
    complex = ampal.load_pdb(folder + input_pdb)
    for chainindex,chainseq in enumerate(complex.sequences):
        if chr(chainindex+65) != flex_chain:
            fixed_pos =[]
            for resi,resn in enumerate(chainseq):
                fixed_pos.append(resi)
                chains.update({chr(chainindex+65):fixed_pos})
        else:
            match = re.search(motif,chainseq)
            start = chainseq.find(match.group(0))
            fixed_pos=[]
            array = motif_to_array(motif)
            for i in range(len(array)):
                fixed_pos.append(start+array[i])
            chains.update({chr(chainindex+65):fixed_pos})
        pdb.update({input_pdb[:-4]:chains})
        with open(folder+input_pdb[:-4]+'.json','w') as f:
            json.dump(pdb,f)

def extract_top_sequences(input_pdb:str,input_folder:str,number_of_sequences:int):
    """
    Parse a ProteinMPNN fasta-style output to extract top scoring sequences.

    Args:
        input_pdb (str): PDB basename used to find the .fa file (without folder prefix).
        input_folder (str): Folder containing `{input_pdb[:-4]}.fa` (ProteinMPNN output format).
        number_of_sequences (int): Number of top sequences to return.

    Returns:
        list[list[str]]: List of sequences (split by '/') for the top `number_of_sequences` designs.

    Errors:
        Raises IOError if the .fa file is missing; may raise KeyError/IndexError if parsing yields unexpected format.
    """
    with open(input_folder + input_pdb[:-4]+'.fa') as f:
        designs=f.readlines()[2:]
        score = []
        sequence = []
        for i in range(0,len(designs)):
            if i%2 == 0:
                x = designs[i].find('global_score')
                score.append(designs[i][x+13:x+18])
            else:
                sequence.append(designs[i])
    data={}
    data.update({'score':score})
    data.update({'sequence':sequence})
    df = pd.DataFrame(data)
    df = df.sort_values(by=['score'],axis=0)

    sequences = []
    for i in range(number_of_sequences):
        sequences.append(df.loc[i,'sequence'][:-1].split('/'))

    return sequences

def tread_structure(input_pdb:str,sequence:str,output_pdb:str):
    """
    Pack side-chains for `sequence` onto the backbone of `input_pdb` and write a PDB.

    Args:
        input_pdb (str): Path to input PDB backbone.
        sequence (str or list): Sequence(s) to pack onto the backbone.
        output_pdb (str): Path to write the resulting PDB.

    Side effects:
        Writes a PDB file at `output_pdb`.

    Errors:
        Propagates exceptions from ampal or SCWRL if packing fails.
    """
    print(sequence)
    assembly = ampal.load_pdb(input_pdb)
    design = pack_side_chains_scwrl(assembly,sequence)
    with open(output_pdb,'w') as f:
        f.write(design.pdb)

def relax_and_score(input_pdb:str,output_pdb:str,output_folder:str,relax_script:str):
    """
    Run Rosetta relax (via rosetta_scripts) on `input_pdb` and write scores to JSON.

    Args:
        input_pdb (str): Path to input PDB to relax.
        output_pdb (str): Path prefix or directory to write relaxed pdb files.
        output_folder (str): Folder where score JSON will be written.
        relax_script (str): Rosetta XML protocol file path.

    Returns:
        None

    Errors:
        Subprocess errors will propagate if Rosetta binary fails.
    """
    subprocess.run(['rosetta_scripts.linuxgccrelease', '-in:file:s', input_pdb, '-parser:protocol', relax_script, '-out:path:pdb', output_pdb, '-scorefile_format', 'json', '-overwrite', '-scorefile',output_folder + 'relax_scores.json'])

def run_mpnn(input_pdb:str,output_folder:str,total_sequences=20,temp=0.2,seed=7, model_weights = path_to_model_weights):
    """
    Run ProteinMPNN to generate sequences for `input_pdb` and save outputs to `output_folder`.

    Args:
        input_pdb (str): Path to input PDB file.
        output_folder (str): Directory to write ProteinMPNN outputs.
        total_sequences (int): Number of sequences per target to sample.
        temp (float): Sampling temperature.
        seed (int): RNG seed.
        model_weights (str): Path to model weights directory.

    Returns:
        None

    Side effects:
        Spawns a subprocess to run ProteinMPNN; writes files to `output_folder`.
    """
    mpnn_opt=['python3.11',
            'path/to/ProteinMPNN/run_mpnn.py',
            '--pdb_path',
            input_pdb, #f string {variable}
            '--out_folder',
            output_folder,
            '--num_seq_per_target',
            str(total_sequences),
            '--sampling_temp',
            str(temp), #how random the output is
            '--batch_size',
            str(5), #should not be too high, ratio between num/seq and batch size should be >=1
            '--omit_AAs',
            "C",
            '--seed',
            str(seed),
            '--fixed_positions_jsonl',
            input_pdb[:-4]+'.json',
            '--path_to_model_weights',
            str(model_weights),
            '--model_name',
            'v_48_020'
            ]
    mpnn = " ".join(mpnn_opt)
    subprocess.run(mpnn,shell=True)

def mpnn_relax(input_folder:str,id:str,input_pdb:str,output_folder:str,flex_chain:str,input_motif:str,number_of_rounds:int,relax_script:str,score_script:str,number_of_designs=1):
    """
    Full MPNN -> relax -> scoring pipeline across multiple rounds.

    Args:
        input_folder (str): Folder containing the initial PDB and intermediate outputs.
        id (str): Identifier used to name intermediate files.
        input_pdb (str): PDB filename (basename) of the input structure.
        output_folder (str): Base folder where `design_round_X` subfolders will be created.
        flex_chain (str): Chain id that is treated as flexible during fixed-position creation.
        input_motif (str): Motif string used to set fixed positions in the flexible chain.
        number_of_rounds (int): How many design/relax rounds to perform.
        relax_script (str): Rosetta relax protocol XML path.
        score_script (str): Rosetta score protocol XML path used in final scoring.
        number_of_designs (int): Number of final designs to return.

    Returns:
        list: The selected final sequences from the last round (first entry returned by caller in many cases).

    Side effects:
        Creates `design_round_X` directories, writes many intermediate files and runs external binaries (ProteinMPNN, Rosetta).
    """
    output_folders = []
    for i in range(number_of_rounds):
        output_folders.append(output_folder + 'design_round_' + str(i+1)+'/')
        if os.path.exists(output_folders[i]) != True:
            subprocess.run(['mkdir',output_folders[i]])

    create_fix_positions(input_folder,input_pdb,flex_chain,input_motif)
    run_mpnn(input_folder + input_pdb,output_folders[0])
    sequence_1 = extract_top_sequences(input_pdb,output_folders[0]+'seqs/',1)[0]
    tread_structure(input_folder + input_pdb,sequence_1,output_folders[0]+id+'_MPNN.pdb')
    relax_and_score(output_folders[0] + id + '_MPNN.pdb',output_folders[0],output_folder,relax_script)

    #extra rounds
    if number_of_rounds > 2:
        for j in range(1,number_of_rounds-1):
            create_fix_positions(output_folders[j-1],id+'_MPNN_0001.pdb',flex_chain,input_motif)
            run_mpnn(output_folders[j-1]+id+'_MPNN_0001.pdb',output_folders[j])
            sequence=extract_top_sequences(id+'_MPNN_0001.pdb',output_folders[j]+'seqs/',1)[0]
            tread_structure(output_folders[j-1]+id+'_MPNN_0001.pdb',sequence,output_folders[j]+id + '_MPNN.pdb')
            relax_and_score(output_folders[j]+id + '_MPNN.pdb',output_folders[j],output_folder,relax_script)

    #Final rounds
    create_fix_positions(output_folders[-2],id+'_MPNN_0001.pdb',flex_chain,input_motif)
    run_mpnn(output_folders[-2]+id+'_MPNN_0001.pdb',output_folders[-1])
    sequences_final = extract_top_sequences(id+'_MPNN_0001.pdb',output_folders[-1]+'seqs/',number_of_designs)
    tread_structure(output_folders[-2]+id+'_MPNN_0001.pdb',sequences_final[0],output_folders[-1]+ id + '_MPNN_final.pdb')
    rosetta_score(output_folders[-1]+ id + '_MPNN_final.pdb',output_folders[-1],id,score_script)
    return sequences_final[0]

def rosetta_score(input_pdb:str,output_folder,id,score_script):
    """
    Run a Rosetta scoring protocol on `input_pdb` and write JSON score to `output_folder/{id}_score.json`.

    Args:
        input_pdb (str): Path to the final PDB to score.
        output_folder (str): Directory where the JSON score file will be written.
        id (str): Identifier used to name the score file.
        score_script (str): Rosetta XML protocol for scoring.

    Returns:
        None

    Side effects:
        Executes Rosetta as a subprocess and writes the score JSON.
    """
    print(output_folder)
    print(id)
    subprocess.run(
        ['rosetta_scripts.linuxgccrelease', '-in:file:s', input_pdb, '-parser:protocol', score_script,'-out:path:all',output_folder, '-scorefile_format', 'json', '-scorefile', output_folder + id + '_score.json'])