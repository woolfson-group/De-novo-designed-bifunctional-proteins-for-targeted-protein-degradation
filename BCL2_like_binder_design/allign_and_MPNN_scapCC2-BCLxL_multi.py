import mpnn_design.mpnn as mpnn
import mpnn_design.create_sequences as create_sequences
import mpnn_design.alphafold  as alphafold
import mpnn_design.analysis as analysis

import subprocess
import os
import pandas as pd

name = 'scapCC2-BCLxL'

output_folder = 'path/to/output/folder/'
model_structure = 'path/to/input/scapCC2N2.pdb'

fixed_structure_folder = 'path/to/input/BCLxL/'
number_of_fixed_structures = 5

fixed_motif = ['Y...L..IGD.F','Y...L..FGD.F','Y...L..ISD.F','Y...L..FSD.F','Y...L..MSD.F','Y...L..MGD.F','I...L..IGD.F','I...L..FGD.F','I...L..ISD.F','I...L..FSD.F','I...L..MSD.F','I...L..MGD.F','F...L..IGD.F','F...L..FGD.F','F...L..ISD.F','F...L..FSD.F','F...L..MSD.F','F...L..MGD.F']


hairpin_core = 'G..L..L...R..L...L..LD..I..L...I.SDPRKK.L...L..L...R..L...I..LD..I..L..G'

relax_script = 'path/to/input/mpnn_design/relax.xml'
score_script = 'path/to/input/mpnn_design/score.xml'
msa_location = 'path/to/input/input/BCLxL.a3m'
flex_chain = 'A'
AlphaFold_original = True
Design = False
mpnn_design_on = True
number_of_relax_rounds = 2
analyse = True
second_core = True

##############################################################################################################################################################################

output_folder_strategy_1 = output_folder + 'strategy_1/'
if os.path.exists(output_folder_strategy_1) != True:
    subprocess.run(['mkdir',output_folder_strategy_1])

output_folder_AlphaFold_original = output_folder_strategy_1+ 'AlphaFold/'
if os.path.exists(output_folder_AlphaFold_original) != True:
    subprocess.run(['mkdir',output_folder_AlphaFold_original])

output_folder_AlphaFold_original_complex = output_folder_strategy_1+ 'AlphaFold_complex/'
if os.path.exists(output_folder_AlphaFold_original_complex) != True:
    subprocess.run(['mkdir',output_folder_AlphaFold_original_complex])

output_folder_strategy_2 = output_folder + 'strategy_2/'
if os.path.exists(output_folder_strategy_2) != True:
    subprocess.run(['mkdir',output_folder_strategy_2])

output_folder_AlphaFold = output_folder_strategy_2+'AlphaFold/'
if os.path.exists(output_folder_AlphaFold) != True:
    subprocess.run(['mkdir',output_folder_AlphaFold])

output_folder_AlphaFold_complex = output_folder_strategy_2+'AlphaFold_complex/'
if os.path.exists(output_folder_AlphaFold_complex) != True:
    subprocess.run(['mkdir',output_folder_AlphaFold_complex])

output_folder_strategy_3 = output_folder + 'strategy_3/'
if os.path.exists(output_folder_strategy_3) != True:
    subprocess.run(['mkdir',output_folder_strategy_3])

output_folder_AlphaFold_2 = output_folder_strategy_3+'AlphaFold/'
if os.path.exists(output_folder_AlphaFold_2) != True:
    subprocess.run(['mkdir',output_folder_AlphaFold_2])

output_folder_AlphaFold_complex_2= output_folder_strategy_3+'AlphaFold_complex/'
if os.path.exists(output_folder_AlphaFold_complex_2) != True:
    subprocess.run(['mkdir',output_folder_AlphaFold_complex_2])

output_folder_strategy_4 = output_folder + 'strategy_4/'
if os.path.exists(output_folder_strategy_4) != True:
    subprocess.run(['mkdir',output_folder_strategy_4])

output_folder_AlphaFold_4 = output_folder_strategy_4+'AlphaFold/'
if os.path.exists(output_folder_AlphaFold_4) != True:
    subprocess.run(['mkdir',output_folder_AlphaFold_4])

output_folder_AlphaFold_complex_4= output_folder_strategy_4+'AlphaFold_complex/'
if os.path.exists(output_folder_AlphaFold_complex_4) != True:
    subprocess.run(['mkdir',output_folder_AlphaFold_complex_4])

create_sequences.create_sequences(name,model_structure,fixed_motif,hairpin_core,output_folder)

input_sequences = create_sequences.read_sequences(output_folder+ 'sequences.csv')

if Design == True:
    for i in range(input_sequences.shape[0]):

        mpnn.tread_structure(model_structure, [input_sequences.loc[i, 'sequences']],
                        output_folder+ input_sequences.loc[i, 'id'] + '.pdb')

        # design 0
        alphafold.run_colabfold(input_sequences.loc[i, 'id'] + '_original', input_sequences.loc[i, 'sequences'],
                                output_folder_AlphaFold_original)
        alphafold.move_AlphaFold(output_folder_AlphaFold_original, input_sequences.loc[i, 'id'] + '_original')
        alphafold.run_colabfold_complex(input_sequences.loc[i, 'id'] + '_original_complex',
                                        input_sequences.loc[i, 'sequences'],
                                        msa_location, output_folder_AlphaFold_original_complex)
        alphafold.move_AlphaFold(output_folder_AlphaFold_original_complex,
                                 'Combined_msa_' + input_sequences.loc[i, 'id'] + '_original_complex')

        for j in range(number_of_fixed_structures):

            create_sequences.super_impose(fixed_structure_folder + 'BCLxL_'+str(j)+'.pdb', output_folder + input_sequences.loc[i, 'id'] + '.pdb', fixed_motif[0],input_sequences.loc[i, 'motif'],
                         output_folder,True,j)
            if create_sequences.steric_clash_filter(output_folder + 'alligned/' + input_sequences.loc[i, 'id'] + '_'+ str(j)+'_alligned.pdb') == True:
                fixed = create_sequences.distance_filter(output_folder+ 'alligned/' + input_sequences.loc[i, 'id'] +'_'+ str(j)+ '_alligned.pdb')
                new_motif = create_sequences.fix_motif_distance(input_sequences.loc[i, 'motives'],fixed)

                if mpnn_design_on == True:
                    #design 1
                    sequences_final = mpnn.mpnn_relax(output_folder+'/alligned/', input_sequences.loc[i, 'id']+'_'+ str(j),
                                             input_sequences.loc[i, 'id'] + '_' + str(j) + '_alligned.pdb', output_folder_strategy_2, flex_chain,
                                             new_motif, number_of_relax_rounds, relax_script,score_script)

                    alphafold.run_colabfold(input_sequences.loc[i, 'id'] + '_'+ str(j)+'_MPNN_final', sequences_final[0], output_folder_AlphaFold)
                    alphafold.move_AlphaFold(output_folder_AlphaFold, input_sequences.loc[i, 'id'] + '_'+ str(j)+'_MPNN_final')
                    alphafold.run_colabfold_complex(input_sequences.loc[i, 'id'] + '_'+ str(j)+'_MPNN_final', sequences_final[0], msa_location,
                                      output_folder_AlphaFold_complex)
                    alphafold.move_AlphaFold(output_folder_AlphaFold_complex, 'Combined_msa_' + input_sequences.loc[i, 'id'] + '_'+ str(j)+'_MPNN_final')


                    #design 2
                    sequences_final = mpnn.mpnn_relax(output_folder+ '/alligned/', input_sequences.loc[i, 'id']+'_'+ str(j),
                                                      input_sequences.loc[i, 'id'] + '_'+ str(j)+ '_alligned.pdb', output_folder_strategy_3, flex_chain,
                                                      input_sequences.loc[i,'motives'], number_of_relax_rounds, relax_script,score_script)

                    alphafold.run_colabfold(input_sequences.loc[i, 'id'] +'_'+ str(j)+ '_MPNN_final', sequences_final[0],
                                            output_folder_AlphaFold_2)
                    alphafold.move_AlphaFold(output_folder_AlphaFold_2, input_sequences.loc[i, 'id'] +'_'+ str(j)+ '_MPNN_final')
                    alphafold.run_colabfold_complex(input_sequences.loc[i, 'id'] + '_'+ str(j)+ '_MPNN_final', sequences_final[0],
                                                    msa_location,
                                                    output_folder_AlphaFold_complex_2)
                    alphafold.move_AlphaFold(output_folder_AlphaFold_complex_2,
                                             'Combined_msa_' + input_sequences.loc[i, 'id'] + '_'+ str(j) + '_MPNN_final')


if analyse == True:

    id = []
    sequences = []

    average_pLDDT_best_model_mon = []
    average_pLDDT_all_models_mon = []
    average_pLDDT_motif_best_model_mon = []
    average_pLDDT_motif_all_models_mon = []

    average_pAE_best_model_mon = []
    average_pAE_all_models_mon = []
    average_pAE_motif_best_model_mon = []
    average_pAE_motif_all_models_mon = []

    rmsd_best_model_mon = []
    average_rmsd_all_models_mon = []
    rmsd_motif_best_model_mon = []
    rmsd_motif_all_models_mon = []

    average_ptm_mon = []
    best_ptm_mon = []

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

    total_score = []
    dG_seperated_dSASA = [] 
    shape_comp = [] 

    average_ptm_com = []
    average_iptm_com = []
    best_ptm_com = []
    best_iptm_com = []


    for i in range(input_sequences.shape[0]):
        output_mon = analysis.analyse_alphafold(
            output_folder_AlphaFold_original + input_sequences.loc[i, 'id'] + '_original',
            input_sequences.loc[i, 'motif'],
            output_folder+ 'alligned/' +
            input_sequences.loc[i, 'id'] + '_0_alligned.pdb')
        output_com = analysis.analyse_alphafold(
            output_folder_AlphaFold_original_complex + 'Combined_msa_' + input_sequences.loc[
                i, 'id'] + '_original_complex',
            input_sequences.loc[i, 'motif'], output_folder+ 'alligned/' + input_sequences.loc[
                i, 'id'] + '_0_alligned.pdb')
        mpnn.rosetta_score(output_folder + 'alligned/' + input_sequences.loc[i, 'id'] + '_0_alligned.pdb', output_folder, input_sequences.loc[i, 'id'] , score_script)
        rosetta_output = analysis.analyse_rosetta_score(
            output_folder + input_sequences.loc[i, 'id'] + '_score.json')

        id.append(input_sequences.loc[i, 'id'] + 'original')
        sequences.append(output_mon[16])

        average_pLDDT_best_model_mon.append(output_mon[0])
        average_pLDDT_all_models_mon.append(output_mon[1])
        average_pLDDT_motif_best_model_mon.append(output_mon[2])
        average_pLDDT_motif_all_models_mon.append(output_mon[3])

        average_pAE_best_model_mon.append(output_mon[4])
        average_pAE_all_models_mon.append(output_mon[5])
        average_pAE_motif_best_model_mon.append(output_mon[6])
        average_pAE_motif_all_models_mon.append(output_mon[7])

        rmsd_best_model_mon.append(output_mon[8])
        average_rmsd_all_models_mon.append(output_mon[9])

        rmsd_motif_best_model_mon.append(output_mon[10])
        rmsd_motif_all_models_mon.append(output_mon[11])

        average_ptm_mon.append(output_mon[12])
        best_ptm_mon.append(output_mon[14])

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
    data.update({'average_pLDDT_best_model_mon': average_pLDDT_best_model_mon})
    data.update({'average_pLDDT_all_models_mon': average_pLDDT_all_models_mon})
    data.update({'average_pLDDT_motif_best_model_mon': average_pLDDT_motif_best_model_mon})
    data.update({'average_pLDDT_motif_all_models_mon': average_pLDDT_motif_all_models_mon})
    data.update({'average_pAE_best_model_mon': average_pAE_best_model_mon})
    data.update({'average_pAE_all_models_mon': average_pAE_all_models_mon})
    data.update({'average_pAE_motif_best_model_mon': average_pAE_motif_best_model_mon})
    data.update({'average_pAE_motif_all_models_mon': average_pAE_motif_all_models_mon})
    data.update({'rmsd_best_model_mon': rmsd_best_model_mon})
    data.update({'average_rmsd_all_models_mon': average_rmsd_all_models_mon})
    data.update({'rmsd_motif_best_model_mon': rmsd_best_model_mon})
    data.update({'rmds_motif_all_models_mon': rmsd_motif_all_models_mon})
    data.update({'best_ptm_mon': best_ptm_mon}) 
    data.update({'average_ptm_mon': average_ptm_mon})
    
    data.update({'average_pLDDT_best_model_com': average_pLDDT_best_model_com})
    data.update({'average_pLDDT_all_models_com': average_pLDDT_all_models_com})
    data.update({'average_pLDDT_motif_best_model_com': average_pLDDT_motif_best_model_com})
    data.update({'average_pLDDT_motif_all_models_com': average_pLDDT_motif_all_models_com})
    data.update({'average_pAE_best_model_com': average_pAE_best_model_com})
    data.update({'average_pAE_all_models_com': average_pAE_all_models_com})
    data.update({'average_pAE_motif_best_model_com': average_pAE_motif_best_model_com})
    data.update({'average_pAE_motif_all_models_com': average_pAE_motif_all_models_com})
    data.update({'rmsd_best_model_com': rmsd_best_model_com})
    data.update({'average_rmsd_all_models_com': average_rmsd_all_models_com})
    data.update({'rmsd_motif_best_model_com': rmsd_best_model_com})
    data.update({'rmds_motif_all_models_com': rmsd_motif_all_models_com})
    data.update({'best_ptm_com': best_ptm_com})
    data.update({'average_ptm_com': average_ptm_com})
    data.update({'best_iptm_com': best_iptm_com})
    data.update({'average_iptm_com': average_iptm_com})
    data.update({'total_score':total_score})
    data.update({'dG_seperated/dSASA':dG_seperated_dSASA})
    data.update({'shape_comp':shape_comp})

    df = pd.DataFrame(data)
    print(df)
    df.to_csv(output_folder+ 'combined_design_no_MPNN.csv')

    id = []
    sequences = []

    average_pLDDT_best_model_mon = []
    average_pLDDT_all_models_mon = []
    average_pLDDT_motif_best_model_mon = []
    average_pLDDT_motif_all_models_mon = []

    average_pAE_best_model_mon = []
    average_pAE_all_models_mon = []
    average_pAE_motif_best_model_mon = []
    average_pAE_motif_all_models_mon = []

    rmsd_best_model_mon = []
    average_rmsd_all_models_mon = []
    rmsd_motif_best_model_mon = []
    rmsd_motif_all_models_mon = []

    average_ptm_mon = []
    best_ptm_mon = []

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

    #input_sequences.shape[0]
    for i in range(input_sequences.shape[0]):
        for j in range(number_of_fixed_structures):
            if create_sequences.steric_clash_filter(
                output_folder+ 'alligned/' + input_sequences.loc[i, 'id'] + '_'+ str(j)+ '_alligned.pdb') == True:
                output_mon = analysis.analyse_alphafold(output_folder_AlphaFold+input_sequences.loc[i,'id'] + '_'+ str(j)+ '_MPNN_final',input_sequences.loc[i, 'motif'],output_folder_strategy_2+ 'design_round_'+str(number_of_relax_rounds)+ '/' + input_sequences.loc[i,'id'] + '_'+ str(j)+ '_MPNN_final.pdb')
                output_com = analysis.analyse_alphafold(output_folder_AlphaFold_complex+'Combined_msa_'+input_sequences.loc[i,'id']+ '_'+ str(j)+'_MPNN_final',input_sequences.loc[i, 'motif'],output_folder_strategy_2+ 'design_round_'+str(number_of_relax_rounds)+ '/' + input_sequences.loc[i,'id'] + '_'+ str(j)+ '_MPNN_final.pdb')
                rosetta_output = analysis.analyse_rosetta_score(output_folder_strategy_2 + 'design_round_' + str(number_of_relax_rounds) + '/' + input_sequences.loc[i, 'id'] + '_' + str(j) + '_score.json')

                id.append(input_sequences.loc[i,'id']+ '_'+ str(j)+'_MPNN_final')
                sequences.append(output_mon[16])

                average_pLDDT_best_model_mon.append(output_mon[0])
                average_pLDDT_all_models_mon.append(output_mon[1])
                average_pLDDT_motif_best_model_mon.append(output_mon[2])
                average_pLDDT_motif_all_models_mon.append(output_mon[3])

                average_pAE_best_model_mon.append(output_mon[4])
                average_pAE_all_models_mon.append(output_mon[5])
                average_pAE_motif_best_model_mon.append(output_mon[6])
                average_pAE_motif_all_models_mon.append(output_mon[7])

                rmsd_best_model_mon.append(output_mon[8])
                average_rmsd_all_models_mon.append(output_mon[9])

                rmsd_motif_best_model_mon.append(output_mon[10])
                rmsd_motif_all_models_mon.append(output_mon[11])

                average_ptm_mon.append(output_mon[12])
                best_ptm_mon.append(output_mon[14])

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
    data.update({'rmsd_best_model_mon':rmsd_best_model_mon})
    data.update({'average_rmsd_all_models_mon':average_rmsd_all_models_mon})
    data.update({'rmsd_motif_best_model_mon':rmsd_best_model_mon})
    data.update({'rmsd_motif_all_models_mon':rmsd_motif_all_models_mon})
    data.update({'best_ptm_mon': best_ptm_mon}) 
    data.update({'average_ptm_mon': average_ptm_mon})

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
    df.to_csv(output_folder+'combined_design_MPNN.csv')



    id = []
    sequences = []

    average_pLDDT_best_model_mon = []
    average_pLDDT_all_models_mon = []
    average_pLDDT_motif_best_model_mon = []
    average_pLDDT_motif_all_models_mon = []

    average_pAE_best_model_mon = []
    average_pAE_all_models_mon = []
    average_pAE_motif_best_model_mon = []
    average_pAE_motif_all_models_mon = []

    rmsd_best_model_mon = []
    average_rmsd_all_models_mon = []
    rmsd_motif_best_model_mon = []
    rmsd_motif_all_models_mon = []

    average_ptm_mon = []
    best_ptm_mon = []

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


    # input_sequences.shape[0]
    for i in range(input_sequences.shape[0]):
        for j in range(number_of_fixed_structures):
            if create_sequences.steric_clash_filter(output_folder + 'alligned/' + input_sequences.loc[i, 'id'] + '_' + str(j) + '_alligned.pdb') == True:
                output_mon = analysis.analyse_alphafold(
                    output_folder_AlphaFold_2 + input_sequences.loc[i, 'id'] + '_' + str(j) + '_MPNN_final',
                    input_sequences.loc[i, 'motif'],
                    output_folder_strategy_3 + 'design_round_' + str(number_of_relax_rounds) + '/' + input_sequences.loc[
                        i, 'id'] + '_' + str(j) + '_MPNN_final.pdb')
                output_com = analysis.analyse_alphafold(
                    output_folder_AlphaFold_complex_2 + 'Combined_msa_' + input_sequences.loc[i, 'id'] + '_' + str(
                        j) + '_MPNN_final', input_sequences.loc[i, 'motif'],
                    output_folder_strategy_3 + 'design_round_' + str(number_of_relax_rounds) + '/' + input_sequences.loc[
                        i, 'id'] + '_' + str(j) + '_MPNN_final.pdb')
                rosetta_output = analysis.analyse_rosetta_score(
                    output_folder_strategy_3 + 'design_round_' + str(number_of_relax_rounds) + '/' +
                    input_sequences.loc[i, 'id'] + '_' + str(j) + '_score.json')


                id.append(input_sequences.loc[i, 'id'] + '_' + str(j) + '_MPNN_final')
                sequences.append(output_mon[16])

                average_pLDDT_best_model_mon.append(output_mon[0])
                average_pLDDT_all_models_mon.append(output_mon[1])
                average_pLDDT_motif_best_model_mon.append(output_mon[2])
                average_pLDDT_motif_all_models_mon.append(output_mon[3])

                average_pAE_best_model_mon.append(output_mon[4])
                average_pAE_all_models_mon.append(output_mon[5])
                average_pAE_motif_best_model_mon.append(output_mon[6])
                average_pAE_motif_all_models_mon.append(output_mon[7])

                rmsd_best_model_mon.append(output_mon[8])
                average_rmsd_all_models_mon.append(output_mon[9])

                rmsd_motif_best_model_mon.append(output_mon[10])
                rmsd_motif_all_models_mon.append(output_mon[11])

                average_ptm_mon.append(output_mon[12])
                best_ptm_mon.append(output_mon[14])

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
    data.update({'rmsd_best_model_mon':rmsd_best_model_mon})
    data.update({'average_rmsd_all_models_mon':average_rmsd_all_models_mon})
    data.update({'rmsd_motif_best_model_mon':rmsd_best_model_mon})
    data.update({'rmsd_motif_all_models_mon':rmsd_motif_all_models_mon})
    data.update({'best_ptm_mon': best_ptm_mon}) 
    data.update({'average_ptm_mon': average_ptm_mon})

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
    df.to_csv(output_folder+ 'combined_design_full_MPNN.csv')

    id = []
    sequences = []

    average_pLDDT_best_model_mon = []
    average_pLDDT_all_models_mon = []

    average_pAE_best_model_mon = []
    average_pAE_all_models_mon = []


    rmsd_best_model_mon = []
    average_rmsd_all_models_mon = []

    average_ptm_mon = []
    best_ptm_mon = []

    average_pLDDT_best_model_com = []
    average_pLDDT_all_models_com = []

    average_pAE_best_model_com = []
    average_pAE_all_models_com = []

    rmsd_best_model_com = []
    average_rmsd_all_models_com = []

    average_ptm_com = []
    average_iptm_com = []
    best_ptm_com = []
    best_iptm_com = []

    total_score = []
    dG_seperated_dSASA = [] 
    shape_comp = [] 

    for i in range(3):
        for j in range(number_of_fixed_structures):

            output_mon = analysis.analyse_alphafold_no_motif(
                output_folder_AlphaFold_4 + input_sequences.loc[i, 'id'] + '_' + str(j) + '_MPNN_final',
                output_folder_strategy_4 + 'design_round_' + str(number_of_relax_rounds) + '/' + input_sequences.loc[
                        i, 'id'] + '_' + str(j) + '_MPNN_final.pdb')
            output_com = analysis.analyse_alphafold_no_motif(
                    output_folder_AlphaFold_complex_4 + 'Combined_msa_' + input_sequences.loc[i, 'id'] + '_' + str(
                        j) + '_MPNN_final',
                    output_folder_strategy_4 + 'design_round_' + str(number_of_relax_rounds) + '/' + input_sequences.loc[
                        i, 'id'] + '_' + str(j) + '_MPNN_final.pdb')
            rosetta_output = analysis.analyse_rosetta_score(
                    output_folder_strategy_4 + 'design_round_' + str(number_of_relax_rounds) + '/' +
                    input_sequences.loc[i, 'id'] + '_' + str(j) + '_score.json')


            id.append(input_sequences.loc[i, 'id'] + '_' + str(j) + '_MPNN_final')
            sequences.append(output_mon[10])

            average_pLDDT_best_model_mon.append(output_mon[0])
            average_pLDDT_all_models_mon.append(output_mon[1])

            average_pAE_best_model_mon.append(output_mon[2])
            average_pAE_all_models_mon.append(output_mon[3])


            rmsd_best_model_mon.append(output_mon[4])
            average_rmsd_all_models_mon.append(output_mon[5])

            average_ptm_mon.append(output_mon[6])
            best_ptm_mon.append(output_mon[8])

            average_pLDDT_best_model_com.append(output_com[0])
            average_pLDDT_all_models_com.append(output_com[1])


            average_pAE_best_model_com.append(output_com[2])
            average_pAE_all_models_com.append(output_com[3])

            rmsd_best_model_com.append(output_com[4])
            average_rmsd_all_models_com.append(output_com[5])

            average_ptm_com.append(output_com[6])
            best_ptm_com.append(output_com[8])
            average_iptm_com.append(output_com[7])
            best_iptm_com.append(output_com[9])

            total_score.append([rosetta_output[0]])
            dG_seperated_dSASA.append([rosetta_output[1]])
            shape_comp.append([rosetta_output[2]])

    data = {}
    data.update({'id': id})
    data.update({'sequences': sequences})
    data.update({'average_pLDDT_best_model_mon': average_pLDDT_best_model_mon})
    data.update({'average_pLDDT_all_models_mon': average_pLDDT_all_models_mon})

    data.update({'average_pAE_best_model_mon': average_pAE_best_model_mon})
    data.update({'average_pAE_all_models_mon': average_pAE_all_models_mon})

    data.update({'rmsd_best_model_mon': rmsd_best_model_mon})
    data.update({'average_rmsd_all_models_mon': average_rmsd_all_models_mon})

    data.update({'best_ptm_mon': best_ptm_mon}) 
    data.update({'average_ptm_mon': average_ptm_mon})

    data.update({'average_pLDDT_best_model_com': average_pLDDT_best_model_com})
    data.update({'average_pLDDT_all_models_com': average_pLDDT_all_models_com})

    data.update({'average_pAE_best_model_com': average_pAE_best_model_com})
    data.update({'average_pAE_all_models_com': average_pAE_all_models_com})

    data.update({'rmsd_best_model_com': rmsd_best_model_com})
    data.update({'average_rmsd_all_models_com': average_rmsd_all_models_com})

    data.update({'best_ptm_com': best_ptm_com})
    data.update({'average_ptm_com': average_ptm_com})
    data.update({'best_iptm_com': best_iptm_com})
    data.update({'average_iptm_com': average_iptm_com})

    data.update({'total_score':total_score})
    data.update({'dG_seperated/dSASA':dG_seperated_dSASA})
    data.update({'shape_comp':shape_comp})

    df = pd.DataFrame(data)
    print(df)
    df.to_csv(output_folder+ 'combined_design_alter_motif_MPNN.csv')