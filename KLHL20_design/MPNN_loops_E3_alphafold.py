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

input_csv = '/path/to/input/output_short_long_sequences.csv'
core = ['GARLAQLKQERAALKQRLAALDQEIAAL','LAALKQERAALEQRIAALDQEIAALEAG']
output_folder = 'path/to/output_alphafold/'
msa_location = 'path/to/input/KLHL20.a3m'
GPU = '1'


def move_AlphaFold(folder,name):
    os.chdir(folder)
    subprocess.run(['mkdir',name])
    for file in glob.glob(name+'*'):
        subprocess.run(['mv',file,name])

def start_end_motif(sequence,motif):
    match = re.search(motif,sequence)
    start = sequence.find(match.group(0))
    end = start + len(motif)
    return start,end

def extract_loop(sequence,core):
    core_1_start,core_1_end = start_end_motif(sequence,core[0])
    core_2_start,core_2_end = start_end_motif(sequence,core[1])
    loop = sequence[core_1_end:core_2_start]

    return loop

def read_sequences(input_csv):
    sequences = pd.read_csv(input_csv)
    print(sequences)
    return sequences

def analyse_alphafold(folder_name,motif):
    os.chdir(folder_name)

    tag = folder_name.split('/')[-1]
    msa_file=open(tag+'.a3m','r')
    lines=msa_file.readlines()
    header=lines.pop(0)
    numbers = header[1:-1].split("\t")
    AA = numbers[0].split(',')
    length = int(AA[0])
    chainseq = lines[1][:length]

    print(folder_name)

    match = re.search(motif,chainseq)
    start_motif = chainseq.find(match.group(0))
    length_motif = len(motif)

    average_pLDDT_models = []
    average_pAE_models = []
    average_pLDDT_motif = []
    average_pAE_motif = []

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

    average_pLDDT_best_model = average_pLDDT_models[0]
    average_pLDDT_all_models = np.mean(average_pLDDT_models)
    average_pLDDT_motif_best_model = average_pLDDT_motif[0]
    average_pLDDT_motif_all_models = np.mean(average_pLDDT_motif)

    average_pAE_best_model = average_pAE_models[0]
    average_pAE_all_models = np.mean(average_pAE_models)
    average_pAE_motif_best_model = average_pAE_motif[0]
    average_pAE_motif_all_models = np.mean(average_pAE_motif)

    return [average_pLDDT_best_model,average_pLDDT_all_models,average_pLDDT_motif_best_model,average_pLDDT_motif_all_models,average_pAE_best_model,average_pAE_all_models,average_pAE_motif_best_model,average_pAE_motif_all_models,chainseq]

def run_colabfold(ids:str, seqs:str, out_dir:str, CSV="sequences.csv"):
    with open(f"{out_dir}{CSV}",'w') as f:
        f.write('id,sequence\n')
        f.write(f"{ids},{seqs}\n")
    opts=['CUDA_VISIBLE_DEVICES='+GPU,'colabfold_batch',"--msa-mode",'single_sequence','--num-recycle','3','--model-type', 'alphafold2_multimer_v3',f"{out_dir}{CSV}", out_dir]
    colabfold = " ".join(opts)
    subprocess.run(colabfold, shell=True)

def run_colabfold_complex(id:str, seq:str, msa:str, out_dir:str):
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


if __name__ == '__main__':

    input_sequences = read_sequences(input_csv)

    output_folder_AlphaFold = output_folder + 'AlphaFold_hairpin/'
    if os.path.exists(output_folder_AlphaFold) != True:
        subprocess.run(['mkdir', output_folder_AlphaFold])

    output_folder_AlphaFold_complex = output_folder + 'AlphaFold_complex/'
    if os.path.exists(output_folder_AlphaFold_complex) != True:
        subprocess.run(['mkdir', output_folder_AlphaFold_complex])

    #for i in range(input_sequences.shape[0]):
    #    run_colabfold(input_sequences.loc[i, 'id'], input_sequences.loc[i, 'sequences'],
    #                            output_folder_AlphaFold)
    #    move_AlphaFold(output_folder_AlphaFold, input_sequences.loc[i, 'id'])
    #    run_colabfold_complex(input_sequences.loc[i, 'id'] + '_complex',
    #                                    input_sequences.loc[i, 'sequences'],
    #                                    msa_location, output_folder_AlphaFold_complex)
    #    move_AlphaFold(output_folder_AlphaFold_complex,
    #                             'Combined_msa_' + input_sequences.loc[i, 'id'] + '_complex')


    id = []
    loop = []
    sequences = []

    average_pLDDT_best_model_mon = []
    average_pLDDT_all_models_mon = []
    average_pLDDT_motif_best_model_mon = []
    average_pLDDT_motif_all_models_mon = []

    average_pAE_best_model_mon = []
    average_pAE_all_models_mon = []
    average_pAE_motif_best_model_mon = []
    average_pAE_motif_all_models_mon = []

    average_pLDDT_best_model_com = []
    average_pLDDT_all_models_com = []
    average_pLDDT_motif_best_model_com = []
    average_pLDDT_motif_all_models_com = []

    average_pAE_best_model_com = []
    average_pAE_all_models_com = []
    average_pAE_motif_best_model_com = []
    average_pAE_motif_all_models_com = []


    for i in range(input_sequences.shape[0]):

        loop_sequence = extract_loop(input_sequences.loc[i, 'sequences'],core)
        print(loop_sequence)
        loop.append(loop_sequence)

        output_mon = analyse_alphafold(output_folder_AlphaFold + input_sequences.loc[i, 'id'], loop_sequence)
        output_com = analyse_alphafold(output_folder_AlphaFold_complex + 'Combined_msa_' + input_sequences.loc[i, 'id'] + '_complex',
                                       loop_sequence)

        id.append(input_sequences.loc[i, 'id'])
        sequences.append(output_mon[8])

        average_pLDDT_best_model_mon.append(output_mon[0])
        average_pLDDT_all_models_mon.append(output_mon[1])
        average_pLDDT_motif_best_model_mon.append(output_mon[2])
        average_pLDDT_motif_all_models_mon.append(output_mon[3])

        average_pAE_best_model_mon.append(output_mon[4])
        average_pAE_all_models_mon.append(output_mon[5])
        average_pAE_motif_best_model_mon.append(output_mon[6])
        average_pAE_motif_all_models_mon.append(output_mon[7])

        average_pLDDT_best_model_com.append(output_com[0])
        average_pLDDT_all_models_com.append(output_com[1])
        average_pLDDT_motif_best_model_com.append(output_com[2])
        average_pLDDT_motif_all_models_com.append(output_com[3])

        average_pAE_best_model_com.append(output_com[4])
        average_pAE_all_models_com.append(output_com[5])
        average_pAE_motif_best_model_com.append(output_com[6])
        average_pAE_motif_all_models_com.append(output_com[7])

    data = {}
    data.update({'id':id})
    data.update({'sequences':sequences})
    data.update({'average_pLDDT_best_model_mon':average_pLDDT_best_model_mon})
    data.update({'average_pLDDT_all_models_mon':average_pLDDT_all_models_mon})
    data.update({'average_pLDDT_motif_best_model_mon':average_pLDDT_motif_best_model_mon})
    data.update({'average_pLDDT_motif_all_models_mon':average_pLDDT_motif_all_models_mon})
    data.update({'average_pAE_best_model_mon':average_pAE_best_model_mon})
    data.update({'average_pAE_all_models_mon':average_pAE_all_models_mon})
    data.update({'average_pAE_motif_best_model_mon':average_pAE_motif_best_model_mon})
    data.update({'average_pAE_motif_all_models_mon':average_pAE_motif_all_models_mon})
    data.update({'average_pLDDT_best_model_com':average_pLDDT_best_model_com})
    data.update({'average_pLDDT_all_models_com':average_pLDDT_all_models_com})
    data.update({'average_pLDDT_motif_best_model_com':average_pLDDT_motif_best_model_com})
    data.update({'average_pLDDT_motif_all_models_com':average_pLDDT_motif_all_models_com})
    data.update({'average_pAE_best_model_com':average_pAE_best_model_com})
    data.update({'average_pAE_all_models_com':average_pAE_all_models_com})
    data.update({'average_pAE_motif_best_model_com':average_pAE_motif_best_model_com})
    data.update({'average_pAE_motif_all_models_com':average_pAE_motif_all_models_com})


    df = pd.DataFrame(data)
    print(df)
    df.to_csv(output_folder+'combined.csv')