#####################################################################################################
#Created by Bram Mylemans 7/12/2021                                                                 #
#INPUT: list of pdb files, target sequence before region of interest (ROI), lenght of ROI           #
#OUTPUT: .csv file with PDB identifier, ROI sequence 												#
#####################################################################################################

#used packages
import csv
import sys
import Bio.SeqUtils
import numpy as np
import pandas as pd
import subprocess
import ampal
from re import search


#input handling

sequence_bROI = str(input('Give sequence after which the region of interest occurs. \n At least 6 residues, depends on the reptitive nature of the sequence: '))
lenght_ROI = int(input('Give the length of the region of interest: '))
list = str(input('Give list of pdb files: '))
query_length = len(sequence_bROI)

sequence_ROI = []

#open list and read pdb files
lines=[line.rstrip('\n') for line in open(list)]

for x in lines:
#read sequence from files and find starting sequence of query
	pdb = ampal.load_pdb(x)
	it = 0
	found = 0
	while found == 0:
		chain = pdb[it]
		seq = str(chain.sequence)
		start = seq.find(sequence_bROI)
		if start == -1:
			it = it + 1
		else:
#extract ROI
			sequence_ROI.append(seq[start+query_length:start+lenght_ROI+query_length])
			found = 1

#convert to dataframe
intermediate_dictionary = {'ID':lines, 'ROI sequence':sequence_ROI}
Data = pd.DataFrame(intermediate_dictionary)

#output
Data.to_csv('Output_Query' + sequence_bROI  + '.csv')
