#!/usr/bin/env python3
import argparse
from Bio import SeqIO

def main(aa,input_gtf,output_gtf):
	sequences=SeqIO.parse(aa, "fasta")
	annotation_count=len(list(sequences))
	sequences=SeqIO.parse(aa, "fasta")
	blacklist=[]
	for seqrecord in sequences:
		if "." not in str(seqrecord.seq[:-1]):
			pass#output.write(">"+str(seqrecord.id)+"\n")
			#output.write(str(seqrecord.seq)+"\n")
		else:
			blacklist.append(".".join(seqrecord.id.split(".")[:-1]))
	output=open(output_gtf,"w")
	print(f"{len(blacklist)} of {annotation_count} proteins with in-frame stops were removed.")
	for line in open(input_gtf):
		if sum([f'gene_id "{id}";' in line for id in blacklist])==0:
			output.write(line)
	output.close()


if __name__ == "__main__":
	parser = argparse.ArgumentParser()
	parser.add_argument('amino_acid_sequences')
	parser.add_argument('input_gtf')
	parser.add_argument('output_gtf')
	args = parser.parse_args()
	main(args.amino_acid_sequences,args.input_gtf,args.output_gtf)
