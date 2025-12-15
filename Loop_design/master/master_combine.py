######################################################################################################
#Created by Bram Mylemans 17/11/2021                                                                #
#INPUT: .match and .seq file from Master                 				            				#
#OUTPUT: .csv file with PDB identifier, seq part A, seq part B, seq in the middle and rmsd          #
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

file_name = input('give .match file name (without file extension): ')
match_file = file_name + '.match'
seq_file = file_name + '.seq'
query_length = int(input('give query length of a single helical fragment, assuming both side have the same size: '))
gap_size = int(input('give gap length: '))

f=open(match_file,"r")
lines=f.readlines()
rmsd=[]
pdb_code=[]
chain_id=[]
sequence_part1=[]
sequence_part2=[]
sequence_loop=[]

#extract rmsd
for x in lines:
	x = x.lstrip()
	rmsd.append((x.split(' ')[0]))

#extract pdb_code and chain id
for x in lines:
	x = x.lstrip()
	full = str(x.split(' ')[1])
	pdb_code.append(full[-10:-6])
	chain_id.append(full[-5:-4])
f.close()

#extract sequences
f=open(seq_file, "r")
lines=f.readlines()

for x in lines:
	trim= x[9:]
	trim = trim.replace(" ","")
	one_letter = Bio.SeqUtils.seq1(trim)
	sequence_part1.append(one_letter[0:(query_length)])
	sequence_part2.append(one_letter[query_length:])

#download pdb files of all found pdbs
for x in pdb_code:
	print(x)
	found = 0
	download = subprocess.run(["wget", "-O", x.upper() + ".tmp", "https://files.rcsb.org/download/" + x.upper() + ".pdb"])

#read sequence from files and find starting sequence of query
	pdb = ampal.load_pdb(x.upper() + ".tmp")
	it = 0
	print(pdb)
	while found == 0:
		chain = pdb[it]
		seq = str(chain.sequence)
		index_x = pdb_code.index(x)
		start = seq.find(sequence_part1[index_x])
		if start == -1:
			it = it + 1
		else:
			sequence_loop.append(seq[start+query_length:start+gap_size+query_length])
			found = 1

#convert to dataframe
intermediate_dictionary = {'ID':pdb_code, 'Chain':chain_id, 'Helix A end sequence':sequence_part1, 'Loop sequence':sequence_loop, 'Helix B start sequence':sequence_part2, 'RMSD':rmsd}
Data = pd.DataFrame(intermediate_dictionary)

#output
Data.to_csv('Output' + file_name + '.csv')
