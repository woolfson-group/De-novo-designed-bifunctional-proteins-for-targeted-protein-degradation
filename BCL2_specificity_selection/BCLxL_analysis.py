import mpnn_design.mpnn as mpnn
import mpnn_design.create_sequences as create_sequences
import mpnn_design.alphafold  as alphafold
import mpnn_design.analysis as analysis
import subprocess
import os
import pandas as pd

name = 'scapCC2-BCLxL'
fixed_structure = 'path/to/input/BCLxL.pdb'
model_structure = '/path/to/input/scapCC2N2.pdb'
output_folder = 'path/to/output/'

fixed_motif = ['Y...L..IGD.F']

input_sequences_csv = 'path/to/input/selected_designs.csv'
score_script = 'path/to/input/mpnn_design/score.xml'
msa_location = 'path/to/input/BCLxL.a3m'

input_sequences = create_sequences.read_sequences(input_sequences_csv)

#################################################################################################################

run_alphafold = False
run_analysis = True

output_folder_alligned = output_folder+ 'alligned/'
if os.path.exists(output_folder_alligned) != True:
    subprocess.run(['mkdir',output_folder_alligned])

output_folder_AlphaFold_complex = output_folder+ 'AlphaFold_complex/'
if os.path.exists(output_folder_AlphaFold_complex) != True:
    subprocess.run(['mkdir',output_folder_AlphaFold_complex])


#################################################################################################################

if run_alphafold == True:
    for i in range(input_sequences.shape[0]):   

        mpnn.tread_structure(model_structure,[input_sequences.loc[i,'sequences']],output_folder + input_sequences.loc[i, 'id'] + '.pdb')
        create_sequences.super_impose(fixed_structure,
                                      output_folder + input_sequences.loc[i, 'id'] + '.pdb', fixed_motif[0],
                                      input_sequences.loc[i, 'motif'],
                                      output_folder)
        alphafold.run_colabfold_complex(input_sequences.loc[i, 'id'], input_sequences.loc[i,'sequences'],
                                        msa_location,
                                        output_folder_AlphaFold_complex)
        alphafold.move_AlphaFold(output_folder_AlphaFold_complex,
                                'Combined_msa_' + input_sequences.loc[i, 'id'])
        mpnn.rosetta_score(output_folder + 'alligned/' + input_sequences.loc[i, 'id'] + '_alligned.pdb', output_folder, input_sequences.loc[i, 'id'] , score_script)

#################################################################################################################

if run_analysis == True:

    id = []
    sequences = []  

    average_pLDDT_best_model_com = []
    average_pLDDT_all_models_com = []
    average_pLDDT_motif_best_model_com = []
    average_pLDDT_motif_all_models_com = []

    average_pAE_best_model_com = []
    average_pAE_all_models_com = []
    average_pAE_motif_best_model_com = []
    average_pAE_motif_all_models_com = []

    rmsd_best_model_com = []
    average_rmsd_all_models_com = []
    rmsd_motif_best_model_com = []
    rmsd_motif_all_models_com = []

    average_ptm_com = []
    average_iptm_com = []
    best_ptm_com = []
    best_iptm_com = []

    total_score = []
    dG_seperated_dSASA = []
    shape_comp = []

    for i in range(input_sequences.shape[0]):   

        output_com = analysis.analyse_alphafold(output_folder_AlphaFold_complex + 'Combined_msa_' + input_sequences.loc[i, 'id'] ,input_sequences.loc[i, 'motif'],output_folder + 'alligned/' + input_sequences.loc[i, 'id'] + '_alligned.pdb')
        rosetta_output = analysis.analyse_rosetta_score(
            output_folder + input_sequences.loc[i, 'id'] + '_score.json')   
        
        id.append(input_sequences.loc[i, 'id'])
        sequences.append(output_com[16])

        average_pLDDT_best_model_com.append(output_com[0])
        average_pLDDT_all_models_com.append(output_com[1])
        average_pLDDT_motif_best_model_com.append(output_com[2])
        average_pLDDT_motif_all_models_com.append(output_com[3])

        average_pAE_best_model_com.append(output_com[4])
        average_pAE_all_models_com.append(output_com[5])
        average_pAE_motif_best_model_com.append(output_com[6])
        average_pAE_motif_all_models_com.append(output_com[7])

        rmsd_best_model_com.append(output_com[8])
        average_rmsd_all_models_com.append(output_com[9])

        rmsd_motif_best_model_com.append(output_com[10])
        rmsd_motif_all_models_com.append(output_com[11])
                
        average_ptm_com.append(output_com[12])
        best_ptm_com.append(output_com[14])
        average_iptm_com.append(output_com[13])
        best_iptm_com.append(output_com[15])


        total_score.append([rosetta_output[0]])
        dG_seperated_dSASA.append([rosetta_output[1]])
        shape_comp.append([rosetta_output[2]])

        data = {}
        data.update({'id': id})
        data.update({'sequences': sequences})
        data.update({'average_pLDDT_best_model_com':average_pLDDT_best_model_com})
        data.update({'average_pLDDT_all_models_com':average_pLDDT_all_models_com})
        data.update({'average_pLDDT_motif_best_model_com':average_pLDDT_motif_best_model_com})
        data.update({'average_pLDDT_motif_all_models_com':average_pLDDT_motif_all_models_com})
        data.update({'average_pAE_best_model_com':average_pAE_best_model_com})
        data.update({'average_pAE_all_models_com':average_pAE_all_models_com})
        data.update({'average_pAE_motif_best_model_com':average_pAE_motif_best_model_com})
        data.update({'average_pAE_motif_all_models_com':average_pAE_motif_all_models_com})
        data.update({'rmsd_best_model_com':rmsd_best_model_com})
        data.update({'average_rmsd_all_models_com':average_rmsd_all_models_com})
        data.update({'rmsd_motif_best_model_com':rmsd_best_model_com})
        data.update({'rmsd_motif_all_models_com':rmsd_motif_all_models_com})
        data.update({'best_ptm_com': best_ptm_com})
        data.update({'average_ptm_com': average_ptm_com})
        data.update({'best_iptm_com': best_iptm_com})
        data.update({'average_iptm_com': average_iptm_com})
        data.update({'total_score':total_score})
        data.update({'dG_seperated/dSASA':dG_seperated_dSASA})
        data.update({'shape_comp':shape_comp})


        df = pd.DataFrame(data)
        print(df)
        df.to_csv(output_folder+'negative_BCLxL_new.csv')




