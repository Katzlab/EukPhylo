# Last updated Jun 02 2025
# Authors: Auden Cote-L'Heureux and Mario Ceron-Romero

# This script runs Guidance in an iterative fashion for more both MSA construction 
# and more rigorous homology assessment than what is offered in EukPhylo part 1.
# Guidance runs until the input number of iterations (--guidance_iters, default = 5) 
# has been reached, or until there are no sequences below the sequence score cutoff.
# All sequences below the score cutoff (--seq_cutoff, default = 0.3) are removed at
# each iteration. By default, EukPhylo does not remove residues that fall below the 
# given residue cutoff (--res_cutoff) and columns that fall below the given column 
# cutoff (--col_cutoff, defaults are 0), though this can be turned on by adjusting 
# these parameters. Outputs at this point are found in the “Guidance_NotGapTrimmed” 
# output folder. We then run MSAs through TrimAl to remove all sites in the alignment 
# that are at least 95% gaps (or --gap_trim_cutoff) generating files in the “Guidance” 
# output folder.

# Users should note that there are two version of Guidance. This script, by default, uses
# the newest version (v2.1). Users who wish to use the older version of Guidance will have 
# to make a small change in guidance.py (look for a comment in the script with the phrase 
# "UNCOMMENT THE FOLLOWING LINE IF USING v2.0.2"). See the Wiki for more information here.

# This step is either intended to be run starting with --start = unaligned (but not raw)
# inputs, meaning one amino acid alignment per OG. It can also be run directly after the
# preguidance step. The run() function is called in two places: in eukphylo.py generally,
# and in contamination.py if the contamination loop is using Guidance as the re-alignment
# method.

#Dependencies
import os, sys, re
from Bio import SeqIO
import csv
#Called in eukphylo.py and contamination.py
def run(params):

	if params.start == 'raw' or params.start == 'unaligned':
		#Checking that pre-Guidance has been run or that unaligned files per OG are provided.
		if params.start == 'raw':
			preguidance_path = params.output + '/Output/Pre-Guidance'
		else:
			preguidance_path = params.data

		if not os.path.isdir(preguidance_path):
			print('\nERROR: The path ' + preguidance_path + ' could not be found when trying to locate pre-Guidance (unaligned) files. Make sure that the --start and --data parameters are correct and/or that the pre-Guidance step ran successfully.\n')
			sys.exit(1)
		
		if len([f for f in os.listdir(preguidance_path) if f.endswith('.fa') or f.endswith('.faa') or f.endswith('.fasta')]) == 0:
			print('\nERROR: No pre-Guidance (unaligned) files could be found at the path ' + preguidance_path + '. Make sure that the --start and --data parameters are correct, that the pre-Guidance step ran successfully, and that the unaligned files are formatted correctly (they must have the file extension .faa, .fa, or .fasta).\n')
			sys.exit(1)

		#Creating intermedate folders that will later be deleted unless running with --keep_temp
		os.mkdir(params.output + '/Output/Intermediate/Guidance')
		os.mkdir(params.output + '/Output/Intermediate/Guidance/Input')
		os.mkdir(params.output + '/Output/Intermediate/Guidance/Output')

		guidance_input = params.output + '/Output/Intermediate/Guidance/Input/'
		os.system('cp -r ' + preguidance_path + '/* ' + guidance_input)
		
		#nseqs_check in Pre-Guidance files before guidance
		ogs_to_exclude = []
		columns_to_sum = ['Am', 'Ba', 'Za', 'EE', 'Pl', 'Op', 'Ex', 'Sr']
		with open(params.output + '/Output/Pre-Guidance_TaxonOccurrence.csv', 'r') as csvfile:
			reader = csv.DictReader(csvfile)
			header = next(reader)  # Skip header
			for row in reader:
				og = row['']
				total = sum(int(row[col]) for col in columns_to_sum)

				if total > 2000:
					ogs_to_exclude.append(og)
		with open('OGs_greater_than_2000.txt', 'w') as outfile:
			for og in ogs_to_exclude:
				outfile.write(og + '\n')

		guidance_removed_file = open(params.output + '/Output/GuidanceRemovedSeqs.txt', 'w')
		guidance_removed_file.write('Sequence\tScore\n')

		too_many_seqs = False

		#For each unaligned AA fasta file
		for file in [f for f in os.listdir(guidance_input) if f.endswith('.fa') or f.endswith('.faa') or f.endswith('.fasta')]:
			nseqs = len([rec for rec in SeqIO.parse(guidance_input + '/' + file, 'fasta')])

			if nseqs > 2000:
				too_many_seqs = True
				#Print if OG has > 2000 seqs
				guidance_log = open(params.output + '/Output/GuidanceLog.txt', 'w')
				guidance_log.write(file + ' has more than 2000 seqs.\nStopping run.')
				guidance_log.close()
				print(file + 'has more than 2000 seqs')
				print('Stopping run.')
				sys.exit('SYSTEM ERROR: Maximum sequence limit (2000) exceeded. Check OGs_greater_than_2000.txt file. ')
			
		if too_many_seqs and not params.allow_large_files:
			return False

		#For each unaligned AA fasta file
		for file in [f for f in os.listdir(guidance_input) if f.endswith('.fa') or f.endswith('.faa') or f.endswith('.fasta')]:
			tax_guidance_outdir = params.output + '/Output/Intermediate/Guidance/Output/' + file.split('.')[0].split('_preguidance')[0]
			os.mkdir(tax_guidance_outdir)

			fail = False
			#For each iteration
			for i in range(params.guidance_iters):
				n_recs = len([r for r in SeqIO.parse(guidance_input + '/' + file, 'fasta')])

				#Guidance can't handle inputs with fewer than 4 sequences
				if n_recs < 4:
					print('\nWARNING: Gene famiily ' + file.split('.')[0].split('_preguidance')[0] + ' contains fewer than 4 sequences after ' + str(i) + ' Guidance iterations, therefore no alignment will be produced for this gene family.\n')
					os.system('rm -rf ' + tax_guidance_outdir)
					if i == 0:
						fail = True
					break

				#Determining MAFFT algorithm based on the number of input sequences
				if n_recs < 200:
					mafft_alg = 'genafpair'
				else:
					mafft_alg = 'auto'

				#For Guidance v2.1 (2025 version) on the grid ... COMMENT OUT THE FOLLOWING LINE IF USING v2.0.2
				#os.system('python ' + params.guidance_path + '/script/guidance_main.py --seqFile ' + guidance_input + '/' + file + ' --msaProgram MAFFT --seqType aa --outDir ' + tax_guidance_outdir + ' --seqCutoff ' + str(params.seq_cutoff) + ' --colCutoff ' + str(params.col_cutoff) + " --outOrder as_input --bootstraps 10 --MSA_Param '\\--" + mafft_alg + " --maxiterate 1000 --thread " + str(params.guidance_threads) + " --bl 62 --anysymbol' > " + params.output + '/Output/Intermediate/Guidance/Output/' + file[:10] + '/log.txt')

				#For Guidance v2.0.2 (origin version in PhyloTol6). UNCOMMENT THE FOLLOWING LINE IF USING v2.0.2
				#os.system('Scripts/guidance.v2.02/www/Guidance/guidance.pl --seqFile ' + guidance_input + '/' + file + ' --msaProgram MAFFT --seqType aa --outDir ' + tax_guidance_outdir + ' --seqCutoff ' + str(params.seq_cutoff) + ' --colCutoff ' + str(params.col_cutoff) + " --outOrder as_input --bootstraps 10 --MSA_Param '\\--" + mafft_alg + " --maxiterate 1000 --thread " + str(params.guidance_threads) + " --bl 62 --anysymbol' > " + params.output + '/Output/Intermediate/Guidance/Output/' + file[:10] + '/log.txt')

				#For UMass Unity users, use the following line and comment out the others:
				#os.system('python3 /work/pi_lkatz_smith_edu/Guidance/guidance_Linux/script/guidance_main.py --seqFile ' + guidance_input + '/' + file + ' --msaProgram MAFFT --seqType aa --outDir ' + tax_guidance_outdir + ' --seqCutoff ' + str(params.seq_cutoff) + ' --colCutoff ' + str(params.col_cutoff) + " --outOrder as_input --bootstraps 10 --MSA_Param '\\--" + mafft_alg + " --maxiterate 1000 --thread " + str(params.guidance_threads) + " --bl 62 --anysymbol' > " + params.output + '/Output/Intermediate/Guidance/Output/' + file[:10] + '/log.txt')

				#For Smith College Grid users, use the following line and comment about the others:
				os.system('python /gridapps/software/Guidance_mid/2.1b-foss-2023a/bin/script/guidance_main.py --seqFile ' + guidance_input + '/' + file + ' --msaProgram MAFFT --seqType aa --outDir ' + tax_guidance_outdir + ' --seqCutoff ' + str(params.seq_cutoff) + ' --colCutoff ' + str(params.col_cutoff) + " --outOrder as_input --bootstraps 10 --MSA_Param '\\--" + mafft_alg + " --maxiterate 1000 --thread " + str(params.guidance_threads) + " --bl 62 --anysymbol' > " + params.output + '/Output/Intermediate/Guidance/Output/' + file[:10] + '/log.txt')

				#Checking for a sequence score file; if not available, Guidance failed.
				if os.path.isfile(tax_guidance_outdir + '/MSA.MAFFT.Guidance2_res_pair_seq.scr_with_Names'):
					#All sequences below score cutoff
					seqs_below = len([line for line in open(tax_guidance_outdir + '/MSA.MAFFT.Guidance2_res_pair_seq.scr_with_Names').readlines()[1:-1] if float(line.split()[-1]) < params.seq_cutoff])
					#If fewer than four were above the cutoff, this OG is done iterating.
					if n_recs - seqs_below < 4:
						print('\nWARNING: Gene famiily ' + file.split('.')[0].split('_preguidance')[0] + ' contains fewer than 4 sequences after ' + str(i + 1) + ' Guidance iterations, therefore no alignment will be produced for this gene family.\n')
						os.system('rm -rf ' + tax_guidance_outdir)
						break
					#If all sequences were above the cutoff, this OG is done iterating.
					if seqs_below == 0 or i == params.guidance_iters - 1:
						print('\nGuidance complete after ' + str(i + 1) + ' iterations for gene family ' + file.split('.')[0].split('_preguidance')[0] + '\n')
						break
					#Recording list of sequences removed by Guidance.
					for line in [line for line in open(tax_guidance_outdir + '/MSA.MAFFT.Guidance2_res_pair_seq.scr_with_Names').readlines()[1:-1] if float(line.split()[-1]) < params.seq_cutoff]:
						guidance_removed_file.write(line)
					#Copying over the old file with the new results
					os.system('cp ' + tax_guidance_outdir + '/Seqs.Orig.fas.FIXED.Without_low_SP_Seq.With_Names ' + guidance_input + '/' + file)
					
					#Handling intermediate files for each iteration.	
					if params.keep_iter:
						if i +1 < params.guidance_iters:
							os.makedirs(params.output + '/Output/Intermediate/Guidance/Iterations/', exist_ok = True)
							os.makedirs(params.output + '/Output/Intermediate/Guidance/Iterations/' + str(i+1)+'/', exist_ok = True)
							os.makedirs(params.output + '/Output/Intermediate/Guidance/Iterations/' + str(i+1) + '/' + file.split('.')[0].split('_preguidance')[0], exist_ok = True)
							iteration_folder = params.output + '/Output/Intermediate/Guidance/Iterations/' + str(i +1) + '/' + file.split('.')[0].split('_preguidance')[0]
							os.system('cp -r ' + tax_guidance_outdir + '/* ' + iteration_folder)
							
							
							if not params.keep_temp:
								for gdir_file in os.listdir(iteration_folder):
									if gdir_file not in ('MSA.MAFFT.Guidance2_res_pair_seq.scr_with_Names', 'MSA.MAFFT.aln.With_Names', 'MSA.MAFFT.Guidance2_res_pair_col.scr', 'log', 'postGuidance_preTrimAl_unaligned.fasta'):
										os.system('rm -r ' + iteration_folder + '/' + gdir_file)
									else:
										if gdir_file == 'MSA.MAFFT.aln.With_Names':
											os.system('mv ' + iteration_folder + '/' + gdir_file + ' ' + iteration_folder + '/' + file.split('.')[0].split('_preguidance')[0] + '_' + gdir_file + '.aln')
										else:
											os.system('mv ' + iteration_folder + '/' + gdir_file + ' ' + iteration_folder + '/' + file.split('.')[0].split('_preguidance')[0] + '_' + gdir_file)
				
					os.system('rm -r ' + tax_guidance_outdir + '/*')
				else:
					fail = True
					break

			#After all iterations, THEN apply residue and column cutoffs
			if not fail:
				#Getting a list of sequences to keep
				seqs2keep = [rec.description for rec in SeqIO.parse(tax_guidance_outdir + '/Seqs.Orig.fas.FIXED.Without_low_SP_Seq.With_Names', 'fasta')]
				orig_seqs = [rec.description for rec in SeqIO.parse(tax_guidance_outdir + '/MSA.MAFFT.aln.With_Names', 'fasta')]
				running_aln = { rec.description : str(rec.seq) for rec in SeqIO.parse(tax_guidance_outdir + '/MSA.MAFFT.aln.With_Names', 'fasta') if rec.description in seqs2keep }

				#Residues that fall below the confidence cutoff (--res_cutoff) are replaced with 'X'
				for site in [(int(line.split()[1]), int(line.split()[0]) - 1) for line in open(tax_guidance_outdir + '/MSA.MAFFT.Guidance2_res_pair_seq.scr').readlines()[1:-1] if float(line.split(' ')[-1].strip()) < params.res_cutoff]:
					if(orig_seqs[site[0]] in seqs2keep):
						running_aln[orig_seqs[site[0]]][site[1]] = 'X'

				#Removing columns below the --col_cutoff
				cols2remove = [int(line.split()[0]) - 1 for line in open(tax_guidance_outdir + '/MSA.MAFFT.Guidance2_res_pair_col.scr').readlines()[1:-1] if float(line.split(' ')[-1].strip()) < params.col_cutoff]
				for seq in running_aln:
					running_aln[seq] = ''.join([running_aln[seq][i] for i in range(len(running_aln[seq])) if i not in cols2remove])

				with open(tax_guidance_outdir + '/postGuidance_preTrimAl_unaligned.fasta', 'w') as o:
					for seq in running_aln:
						o.write('>' + seq + '\n' + str(running_aln[seq]).replace('-', '') + '\n\n')

				#Aligning one last time after removing the final set of sequences and applying the res and col cutoffs
				print('mafft ' + tax_guidance_outdir + '/postGuidance_preTrimAl_unaligned.fasta > ' + tax_guidance_outdir + '/' + file.split('.')[0].split('_preguidance')[0] + '_postGuidance_preTrimAl_aligned.fasta')
				os.system('mafft ' + tax_guidance_outdir + '/postGuidance_preTrimAl_unaligned.fasta > ' + tax_guidance_outdir + '/' + file.split('.')[0].split('_preguidance')[0] + '.postGuidance_preTrimAl_aligned.fasta')

				#Gap trimming
				os.system('Scripts/trimal-trimAl/source/trimal -in ' + tax_guidance_outdir + '/' + file.split('.')[0].split('_preguidance')[0] + '.postGuidance_preTrimAl_aligned.fasta -out ' + tax_guidance_outdir + '/' + file.split('.')[0].split('_preguidance')[0] + '.70gapTrimmed.fasta -gapthreshold ' + str(params.trimal_cutoff) + ' -fasta')

				#Copying over final aligments (pre and post gap trimming) into output folder.
				os.system('cp ' + tax_guidance_outdir + '/' + file.split('.')[0].split('_preguidance')[0] + '.70gapTrimmed.fasta ' + params.output + '/Output/Guidance/' + file.split('.')[0].split('_preguidance')[0] + '.70gapTrimmed.fasta')
				os.system('cp ' + tax_guidance_outdir + '/' + file.split('.')[0].split('_preguidance')[0] + '.postGuidance_preTrimAl_aligned.fasta ' + params.output + '/Output/NotGapTrimmed/' + file.split('.')[0].split('_preguidance')[0] + '.postGuidance_preTrimAl_aligned.fasta')
				
				#Removing intermediate files if not --keep_temp
				if not params.keep_temp:
					for gdir_file in os.listdir(tax_guidance_outdir):
						if gdir_file not in ('MSA.MAFFT.Guidance2_res_pair_seq.scr_with_Names', 'MSA.MAFFT.aln.With_Names', 'MSA.MAFFT.Guidance2_res_pair_col.scr', 'log', 'postGuidance_preTrimAl_unaligned.fasta'):
							os.system('rm -r ' + tax_guidance_outdir + '/' + gdir_file)
						else:
							if gdir_file == 'MSA.MAFFT.aln.With_Names':
								os.system('mv ' + tax_guidance_outdir + '/' + gdir_file + ' ' + tax_guidance_outdir + '/' + file.split('.')[0].split('_preguidance')[0] + '_' + gdir_file + '.aln')
							else:
								os.system('mv ' + tax_guidance_outdir + '/' + gdir_file + ' ' + tax_guidance_outdir + '/' + file.split('.')[0].split('_preguidance')[0] + '_' + gdir_file)

		os.system('python Scripts/CountTaxonOccurence.py -i ' + params.output + '/Output/Guidance/')
		os.system('mv Guidance_TaxonOccurrence.csv ' + params.output + '/Output/')

		guidance_removed_file.close()
		return True


























