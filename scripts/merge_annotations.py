#!/usr/bin/env python3

from Bio import SeqIO
from Bio.Seq import Seq
import argparse


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("genome", type=str, help="Fasta genome used when producing input GTF files.")
    parser.add_argument('homology_gtf', type=str,
                        help="GTF file produced through mapping a reference transcriptome to your genome")
    parser.add_argument('rnaseq_gtf', type=str,
                        help="GTF file produced through TransDecoder prediction of RNA-Seq read mapping")
    parser.add_argument('braker3_gtf', type=str,
                        help="GTF file produced through BRAKER3 protein prediction")
    parser.add_argument("output_gtf", type=str, help="Output merged GTF file", default="sample_output.gtf")
    args = parser.parse_args()

    # Parse input files
    contigs = dict()  # genome fasta dict
    for seq_record in SeqIO.parse(args.genome, "fasta"):
        contigs[seq_record.id] = str(seq_record.seq)
    sources = {"homology": args.homology_gtf, "braker3": args.braker3_gtf, "rnaseq": args.rnaseq_gtf}

    pos_transcripts = dict()  # all positive strand input transcripts
    neg_transcripts = dict()  # all negative strand input transcripts
    for source, file in sources.items():
        pos_transcripts[source], neg_transcripts[source] = parse_gtf(file, contigs)

    output = open(args.output_gtf, "w")
    genes_found, gene_scores = [], []
    current_direction_matrix = None  # matrix of steps taken during dynamic programming
    for contig, seqs in contigs.items():
        length = len(seqs)
        current_matrix = None  # dynamic programming matrix with intron, 3 exon and intergenic states, containing evidence level scores
        starts = dict()  # dictionary indexed by start site, containing names of relevant genes in input evidence
        current_genes = {source: "" for source, ignore in sources.items()}

        for source, file in sources.items():
            starts[source] = {geneval.exon_starts[0]: [geneval.name, geneval.exon_frames[0]] for genename, geneval in
                              pos_transcripts[source][contig].items()}
        annotation_exists = False
        for source in sources.keys():
            if len(pos_transcripts[source][contig]) > 0:
                annotation_exists = True

        ### find positive strand genes on this contig
        if annotation_exists:  # skip predicting genes on this contig if there are no positive strand input genes
            for pos in range(1, length + 1):  # go through contig in forward direction.
                starts_found = []
                for source in sources.keys():
                    # for frame in [0,1,2]:
                    if pos in starts[source].keys() and starts[source][pos][1] == 0:
                        starts_found.append((source, starts[source][pos][1]))

                if len(starts_found) > 0:  # if any input data type has a gene at this position, try starting a gene here
                    if current_matrix is None:  # start new gene at newly found start site.  seperate states for each frame

                        current_matrix = [[0, sum([frame == 0 for source, frame in starts_found]),
                                           sum([frame == 1 for source, frame in starts_found]),
                                           sum([frame == 2 for source, frame in starts_found]),
                                           0]]  # evidence scores for exon0, exon1, exon2, intron and intergenic states
                        matrix_start = pos
                        current_direction_matrix = [
                            ["none", "none", "none", "none", "none"]]  # matrix of steps between states taken
                        frameshift_matrix = [[0, 0, 0, 0, 0]]
                        exon_length_matrix = [[0, 0, 0, 0, 0]]
                        for source in starts_found:
                            current_genes[source[0]] = starts[source[0]][pos][0]
                    else:  # current gene is ongoing, include newly found evidence source in this gene
                        for source in starts_found:
                            current_genes[source[0]] = starts[source[0]][pos][0]

                if current_matrix is not None:  # gene is ongoing so add any exon-intron-intergenic boundaries at this point
                    frameshift_matrix.append([0, 0, 0, 0, 0])
                    exon_length_matrix.append([0, 0, 0, 0, 0])
                    current_matrix.append([0, 0, 0, 0, 0])  # matrix of scores (intergenic, exon1,exon2,exon3, intron)
                    current_direction_matrix.append(["none", "none",
                                                     "none", "none",
                                                     "none"])  # matrix of paths taken, storing previous state at each cell

                    ####decide path for intergenic state (can come from exon or intergenic)
                    current_matrix, current_direction_matrix, frameshift_matrix, exon_length_matrix = pick_best_intergenic_path(
                        current_genes, current_matrix, current_direction_matrix, frameshift_matrix, exon_length_matrix,
                        pos_transcripts,
                        contig, pos)

                    ### decide path for intron state (can come from intron or exon )
                    current_matrix, current_direction_matrix, frameshift_matrix, exon_length_matrix = pick_best_intron_path(
                        current_genes, current_matrix, current_direction_matrix, frameshift_matrix, exon_length_matrix,
                        pos_transcripts,
                        contig, pos, "+")

                    ### decide path for exon states (can come from intron, exon or intergenic)
                    current_matrix, current_direction_matrix, frameshift_matrix, exon_length_matrix = pick_best_exon_path(
                        current_genes, current_matrix, current_direction_matrix, frameshift_matrix, exon_length_matrix,
                        pos_transcripts,
                        contig, pos, starts_found, "+", contigs)

                ### now check if a gene has finished and if so, determine its optimal path
                if sum([current_gene == "" for source, current_gene in
                        current_genes.items()]) == 3:  # no evidence types are currently in a gene

                    if current_matrix is not None:  # if a score matrix is present but no evidence types are in a gene, this means that a gene has just finished
                        path, score = find_best_path(current_matrix, current_direction_matrix, frameshift_matrix,
                                                     matrix_start,
                                                     "+")  # backtrack through direction matrix to find optimal path for newly concluded gene
                        if len(path) > 0:
                            genes_found.append(["+", path])
                            gene_scores.append(score)
                        current_direction_matrix = None
                        current_matrix = None
                elif sum([current_gene == "" for source, current_gene in
                          current_genes.items()]) == 0:  # all evidence types are currently in a gene
                    current_matrix[-1][0] = 0  # forcibly set score to 0 as no evidence types support it currently

        #### now find negative strand genes on this contig
        annotation_exists = False
        for source in sources.keys():
            if len(neg_transcripts[source][contig]) > 0:
                annotation_exists = True

        if annotation_exists:  # skip predicting genes on this contig if there are no negative strand input genes
            current_direction_matrix, current_matrix = None, None
            starts = dict()
            current_genes = {source: "" for source, ignore in sources.items()}

            for source, file in sources.items():
                starts[source] = {geneval.exon_starts[0]: [geneval.name, geneval.exon_frames[0]] for
                                  genename, geneval in
                                  neg_transcripts[source][contig].items()}

            for pos in range(length + 1, 1, -1):  # go through contig in reverse direction
                starts_found = []
                for source in sources.keys():
                    if pos in starts[source].keys() and starts[source][pos][1] == 0:
                        starts_found.append((source, starts[source][pos][1]))

                if len(starts_found) > 0:
                    if current_matrix is None:  # If no gene is currently ongoing, start a new gene at the newly found start site

                        current_matrix = [[0, sum([frame == 0 for source, frame in starts_found]),
                                           sum([frame == 1 for source, frame in starts_found]),
                                           sum([frame == 2 for source, frame in starts_found]),
                                           0]]  # initial evidence scores for exon, intron and intergenic states
                        matrix_start = pos
                        current_direction_matrix = [["none", "none", "none", "none", "none"]]
                        frameshift_matrix = [[0, 0, 0, 0, 0]]
                        exon_length_matrix = [[0, 0, 0, 0, 0]]
                        for source in starts_found:
                            current_genes[source[0]] = starts[source[0]][pos][0]
                    else:  # current gene is ongoing, include newly found evidence source in this gene
                        for source in starts_found:
                            current_genes[source[0]] = starts[source[0]][pos][0]
                if current_matrix is not None:  # gene is ongoing so add any exon-intron-intergenic boundaries at this point

                    current_matrix.append(
                        [0, 0, 0, 0, 0])  # matrix of scores (intergenic, exon1,exon2,exon3), initially all 0
                    current_direction_matrix.append(["none", "none",
                                                     "none", "none",
                                                     "none"])  # matrix of paths taken, storing previous state at each cell
                    frameshift_matrix.append([0, 0, 0, 0, 0])
                    exon_length_matrix.append([0, 0, 0, 0, 0])

                    ### decide path for intergenic state (can come from exon or intergenic)
                    current_matrix, current_direction_matrix, frameshift_matrix, exon_length_matrix = pick_best_intergenic_path(
                        current_genes,
                        current_matrix,
                        current_direction_matrix,
                        frameshift_matrix, exon_length_matrix,
                        neg_transcripts,
                        contig, pos)

                    ### decide path for intron state (can come from intron or exon )
                    current_matrix, current_direction_matrix, frameshift_matrix, exon_length_matrix = pick_best_intron_path(
                        current_genes, current_matrix, current_direction_matrix, frameshift_matrix, exon_length_matrix,
                        neg_transcripts,
                        contig, pos, "-")

                    ### decide path for exon state (can come from intron, exon or intergenic)
                    current_matrix, current_direction_matrix, frameshift_matrix, exon_length_matrix = pick_best_exon_path(
                        current_genes, current_matrix, current_direction_matrix, frameshift_matrix, exon_length_matrix,
                        neg_transcripts,
                        contig, pos, starts_found, "-", contigs)

                ### now check if a gene has finished and if so, determine its optimal path
                if sum([current_gene == "" for source, current_gene in
                        current_genes.items()]) == 3:  # no evidenece types currently in a gene

                    if current_matrix is not None:  # a gene has just finished at this position
                        path, score = find_best_path(current_matrix, current_direction_matrix, frameshift_matrix,
                                                     matrix_start, "-")
                        if len(path) > 0:
                            genes_found.append(["-", path])
                            gene_scores.append(score)
                        current_direction_matrix = None
                        current_matrix = None
                        frameshift_matrix = None
                        exon_length_matrix = None
                elif sum([current_gene == "" for source, current_gene in
                          current_genes.items()]) == 0:  # forcibly set intergenic score to 0 as no evidence types support it currently
                    current_matrix[-1][0] = 0

        genes_found = polish_ends(genes_found, contigs[
            contig])  # adjust start and stop positions of genes where start and stop codons are found in the immediate vicinity of their current boundaries

        #### We are done searching for genes in this contig, so write the found genes to output file
        for i, val in enumerate(genes_found):
            if val != "":
                strand = val[0]
                gene = val[1]

                if len(gene) > 1:
                    if strand == "+":
                        output.write("\t".join(
                            [contig, "multi_annotation_consensus", "gene", str(gene[0][0]),
                             str(gene[-1][0]), "0", strand, ".",
                             f'gene_id "{contig}_consensus_gene_{i}" ; mean_score "{gene_scores[i]}"; total_exons "{sum(["exon" in section[2] for section in gene])}"']) + ";\n")
                        output.write("\t".join(
                            [contig, "multi_annotation_consensus", "transcript", str(gene[0][0]),
                             str(gene[-1][0]), "0", strand, ".",
                             f'gene_id "{contig}_consensus_gene_{i}"; transcript_id "{contig}_consensus_gene_{i}.t1"']) + ";\n")

                    elif strand == "-":
                        output.write("\t".join(
                            [contig, "multi_annotation_consensus", "gene", str(gene[-1][0]),
                             str(gene[0][0]), "0", strand, ".",
                             f'gene_id "{contig}_consensus_gene_{i}"; mean_score "{gene_scores[i]}"; total_exons "{sum(["exon" in section[2] for section in gene])}"']) + ";\n")
                        output.write("\t".join(
                            [contig, "multi_annotation_consensus", "transcript", str(gene[-1][0]),
                             str(gene[0][0]), "0", strand, ".",
                             f'gene_id "{contig}_consensus_gene_{i}"; transcript_id "{contig}_consensus_gene_{i}.t1"']) + ";\n")

                    exons_found = []
                    for section in gene:
                        if "exon" in section[2]:  # starting exon
                            exons_found.append([section[0]])
                        elif "exon" in section[1] and len(
                                exons_found) > 0:  # finishing exon, FIGURE OUT HOW TO REMOVE SECOND CHECK
                            exons_found[-1].append(section[3])
                            exons_found[-1].append(section[0])

                    for exon in exons_found:
                        if len(exon) == 3:
                            if strand == "+":
                                output.write("\t".join(
                                    [contig, "multi_annotation_consensus", "exon",
                                     str(exon[0]), str(exon[2]), "0", strand, ".",
                                     f'gene_id "{contig}_consensus_gene_{i}"; transcript_id "{contig}_consensus_gene_{i}.t1"']) + ";\n")
                                output.write("\t".join(
                                    [contig, "multi_annotation_consensus", "CDS",
                                     str(exon[0]), str(exon[2]), "0", strand, str(exon[1]),
                                     f'gene_id "{contig}_consensus_gene_{i}"; transcript_id "{contig}_consensus_gene_{i}.t1"']) + ";\n")
                            else:
                                output.write("\t".join(
                                    [contig, "multi_annotation_consensus", "exon",
                                     str(exon[2]), str(exon[0]), "0", strand, ".",
                                     f'gene_id "{contig}_consensus_gene_{i}"; transcript_id "{contig}_consensus_gene_{i}.t1"']) + ";\n")
                                output.write("\t".join(
                                    [contig, "multi_annotation_consensus", "CDS",
                                     str(exon[2]), str(exon[0]), "0", strand, str(exon[1]),
                                     f'gene_id "{contig}_consensus_gene_{i}"; transcript_id "{contig}_consensus_gene_{i}.t1"']) + ";\n")
            genes_found = []
    output.close()


def pick_best_intergenic_path(current_genes, current_matrix, current_direction_matrix, frameshift_matrix,
                              exon_length_matrix, transcripts,
                              contig, pos):
    ### at a given position, determine the highest-scoring source state for an intergenic state, with the options being moving from an exon or staying at in an intergenic state
    stay_at_intergenic_score = sum([val == "" for source, val in
                                    current_genes.items()])  # intergenic score is sum of evidence types which are not currently in a gene
    if stay_at_intergenic_score > 0:
        stay_at_intergenic_score = stay_at_intergenic_score + current_matrix[-2][
            0]  # add intergenic score increase to previous position's intergenic score to determine score for staying in the intergenic state
    else:
        stay_at_intergenic_score = -1  # no support for intergenic state at this position i.e. all evidence types are currently in a gene.  Use -1 to indicate an invalid path

    exon_to_intergenic_scores = [0, 0, 0]
    for frame in [0, 1, 2]:
        for source, current_gene in current_genes.items():
            if current_gene != "":  # the given evidence source (braker3, homology or rnaseq) is currently in a gene
                if (transcripts[source][contig][current_gene].exon_stops[
                    -1] == pos and transcripts[source][contig][current_gene].exon_global_frames[
                    -1] == frame):  # if evidence supports gene ending here, the last exon stop will equal this position
                    exon_to_intergenic_scores[frame] += 1
                    if source == "braker3" or source == "augustus":
                        exon_to_intergenic_scores[frame] += 0.8
                    current_genes[source] = ""

    current_best_score = stay_at_intergenic_score
    for frame in [0, 1, 2]:
        if exon_to_intergenic_scores[frame] > 0:  # exon stop was found at this position and frame

            exon_to_intergenic_scores[frame] += current_matrix[-2][
                1 + frame]  # add to current exon score as this would be moving from exon to intergenic

        else:
            exon_to_intergenic_scores[frame] = -1

        if exon_to_intergenic_scores[
            frame] > current_best_score:  # decide whether to move from exon or from intergenic (moving from intron to intergenic is not allowed)
            current_matrix[-1][0] = exon_to_intergenic_scores[frame]
            current_direction_matrix[-1][0] = f"exon{frame}"
            current_best_score = exon_to_intergenic_scores[frame]
    if current_direction_matrix[-1][0] == 0:
        current_matrix[-1][0] = stay_at_intergenic_score
        current_direction_matrix[-1][0] = "intergenic"
    return current_matrix, current_direction_matrix, frameshift_matrix, exon_length_matrix


def pick_best_exon_path(current_genes, current_matrix, current_direction_matrix, frameshift_matrix, exon_length_matrix,
                        transcripts,
                        contig, pos, starts_found, direction, contigs):
    ### at a given position, determine the highest-scoring source state for an exon, with the options being staying at the current frame exon, moving from an intron, or moving from an intergenic state
    stay_at_exon_scores = [0, 0, 0]  # scores for frame0,frame1,frame2

    ### determine which evidence types are currently in an exon, and if so, which frame
    for source, current_gene in current_genes.items():
        if current_gene != "":
            gene = transcripts[source][contig][current_gene]
            for frame in [0, 1, 2]:
                for i in range(len(gene.exon_starts)):
                    if gene.exon_global_frames[i] == frame:
                        if direction == "+":
                            if pos > gene.exon_starts[i] and pos < gene.exon_stops[
                                i]:  # this position is within the range of an input exon, so is a valid exon state
                                stay_at_exon_scores[frame] += 1
                                if source == "braker3" or source == "augustus":
                                    stay_at_exon_scores[frame] += 0.8
                                break  # break is necessary to avoid weighting one evidence type more than others if it has multiple transcripts with an exon at this point

                        elif direction == "-":
                            if pos < gene.exon_starts[i] and pos > gene.exon_stops[i]:
                                stay_at_exon_scores[frame] += 1
                                if source == "braker3" or source == "augustus":
                                    stay_at_exon_scores[frame] += 0.8
                                break

    for frame in [0, 1, 2]:
        if stay_at_exon_scores[frame] > 0:
            stay_at_exon_scores[frame] += current_matrix[-2][
                1 + frame]  # score of current exon state at specified frame
        else:
            stay_at_exon_scores[frame] = min(-1, stay_at_exon_scores[
                frame])  # invalid path, no evidence types support this exon state at this position
    intron_to_exon_scores = [0, 0, 0]

    # determine how many evidence types support starting an exon at this state
    frameshift = None
    for source, current_gene in current_genes.items():
        if current_gene != "":
            for i in range(len(transcripts[source][contig][current_gene].exon_starts)):
                if pos == transcripts[source][contig][current_gene].exon_starts[i]:
                    if ((frameshift_matrix[-2][4] +
                         transcripts[source][contig][current_gene].exon_frames[i]) % 3 == 0):
                        intron_to_exon_scores[transcripts[source][contig][current_gene].exon_global_frames[i]] += 1
                        if source == "braker3" or source == "augustus":
                            intron_to_exon_scores[
                                transcripts[source][contig][current_gene].exon_global_frames[i]] += 0.8
                        frameshift = transcripts[source][contig][current_gene].exon_frames[i]
    for frame in [0, 1, 2]:
        if intron_to_exon_scores[frame] > 0:  # exon start was found
            if current_matrix[-2][4] == -1:
                intron_to_exon_scores[frame] += current_matrix[-3][4]
            else:
                intron_to_exon_scores[frame] += current_matrix[-2][4]  # add to current intron score
        else:
            intron_to_exon_scores[frame] = -1  # invalid path

    # intergenic to exon score was already decided when checking for start sites way earlier, keep this score
    intergenic_to_exon_scores = [0, 0, 0]
    for frame in [0, 1, 2]:
        if sum([val == frame for source, val in starts_found]) > 0:
            intergenic_to_exon_scores[frame] = current_matrix[-2][1]  #####

        else:
            intergenic_to_exon_scores[frame] = -1

    ### decide which path to take
    for frame in [0, 1, 2]:
        best_score = max([stay_at_exon_scores[frame], intron_to_exon_scores[frame], intergenic_to_exon_scores[frame]])
        if best_score == stay_at_exon_scores[frame]:
            current_matrix[-1][1 + frame] = stay_at_exon_scores[frame]
            frameshift_matrix[-1][1 + frame] = frameshift_matrix[-2][1 + frame]
            current_direction_matrix[-1][1 + frame] = f"exon{frame}"
            if stay_at_exon_scores[frame] == -1:
                exon_length_matrix[-1][1 + frame] = 0
            else:
                exon_length_matrix[-1][1 + frame] = exon_length_matrix[-2][1 + frame] + 1
        elif best_score == intron_to_exon_scores[frame] and intron_to_exon_scores[frame] > intergenic_to_exon_scores[
            frame]:
            current_matrix[-1][1 + frame] = intron_to_exon_scores[frame]
            current_direction_matrix[-1][1 + frame] = "intron"
            frameshift_matrix[-1][1 + frame] = frameshift
            exon_length_matrix[-1][1 + frame] = 1
        else:
            current_matrix[-1][1 + frame] = intergenic_to_exon_scores[frame]
            frameshift_matrix[-1][1 + frame] = 0  ####
            current_direction_matrix[-1][1] = "intergenic"
            exon_length_matrix[-1][1 + frame] = 1
    return current_matrix, current_direction_matrix, frameshift_matrix, exon_length_matrix


def pick_best_intron_path(current_genes, current_matrix, current_direction_matrix, frameshift_matrix,
                          exon_length_matrix, transcripts,
                          contig, pos, direction):
    ### at a given position, determine the highest-scoring source state for an intron, with the options being staying in an intron, or moving from an exon of any frame
    stay_at_intron_score = current_matrix[-2][4]

    ### determine how many evidence types are currently in an intron
    for source, current_gene in current_genes.items():
        if current_gene != "":
            for intron_start, intron_stop in zip(
                    transcripts[source][contig][current_gene].intron_starts,
                    transcripts[source][contig][current_gene].intron_stops):
                if direction == "+":
                    if pos > intron_start and pos < intron_stop:
                        stay_at_intron_score += 1
                        if source == "braker3" or source == "augustus":
                            stay_at_intron_score += 0.8
                        break
                elif direction == "-":
                    if pos < intron_start and pos > intron_stop:
                        stay_at_intron_score += 1
                        if source == "braker3" or source == "augustus":
                            stay_at_intron_score += 0.8
                        break

    exon_to_intron_scores = [0, 0, 0]
    current_best_frame = 0

    ### determine how many evidence types support an exon-to-intron transition at this state
    frameshifts = [0, 0, 0]
    for frame in [0, 1, 2]:
        for source, current_gene in current_genes.items():
            if current_gene != "":
                for i, stop in enumerate(transcripts[source][contig][current_gene].exon_stops[
                                         :-1]):  # subset to ignore last exon stop, which supports moving to intergenic, not to intron.  this is a bit naive
                    if transcripts[source][contig][current_gene].exon_global_frames[
                        i] == frame and stop == pos and pos not in transcripts[source][contig][current_gene].gene_stops:
                        exon_to_intron_scores[frame] += 1
                        if source == "braker3" or source == "augustus":
                            exon_to_intron_scores[frame] += 0.8
                        frameshifts[frame] = (exon_length_matrix[-2][1 + frame] - frameshift_matrix[-2][
                            1 + frame] + 1) % 3

        if exon_to_intron_scores[
            frame] == 0:  # an exon stop was not found in the input evidence, so moving from an exon is an invalid path
            exon_to_intron_scores[frame] = -1
        else:
            exon_to_intron_scores[frame] += current_matrix[-2][1 + frame]  # score of current exon state

        if exon_to_intron_scores[
            frame] > exon_to_intron_scores[current_best_frame]:  # decide whether to move from exon or from intergenic
            current_best_frame = frame
    if exon_to_intron_scores[
        current_best_frame] > stay_at_intron_score and exon_to_intron_scores[
        current_best_frame] > 0:  # moving from an exon gets a higher score than staying at an intron
        current_matrix[-1][4] = exon_to_intron_scores[
            current_best_frame]

        current_direction_matrix[-1][4] = f"exon{current_best_frame}"
        frameshift_matrix[-1][4] = frameshifts[current_best_frame]
    elif stay_at_intron_score >= current_matrix[-2][4]:
        current_matrix[-1][4] = stay_at_intron_score
        current_direction_matrix[-1][4] = f"intron"
        frameshift_matrix[-1][4] = frameshift_matrix[-2][4]
    return current_matrix, current_direction_matrix, frameshift_matrix, exon_length_matrix


def find_best_path(current_matrix, current_direction_matrix, frameshift_matrix, matrix_start, direction):
    #### find the highest score in a completed dynamic programming matrix, and backtrack through the steps taken to determine the optimal sequence of steps
    local_best_score_x, local_best_score_y = -1, 0
    best_score_x, best_score_y = -1, 0
    for x, row in enumerate(current_matrix):

        for y, score in enumerate(row):
            if y == 0:
                if score >= current_matrix[best_score_x][best_score_y]:
                    best_score_x, best_score_y = x, y
            if score >= current_matrix[local_best_score_x][local_best_score_y]:
                local_best_score_x, local_best_score_y = x, y

    i, j = best_score_x, best_score_y
    last_state = ['intergenic', 'exon0', 'exon1', 'exon2', 'intron'][best_score_y]

    path = []
    states = {"intergenic": 0, "exon0": 1, "exon1": 2, "exon2": 3, "intron": 4}
    while i > 0:
        if i != best_score_x and current_matrix[i][j] < 0:
            break
        if current_direction_matrix[i][j] in states.keys():
            j = states[current_direction_matrix[i][j]]  # determine next state in path
        else:
            break

        if current_direction_matrix[i][j] != last_state:  # moving from one state to another
            if direction == "+":
                path.append([i + matrix_start - 1, current_direction_matrix[i][j], last_state, frameshift_matrix[i][j]])
            elif direction == "-":
                path.append([matrix_start + 1 - i, current_direction_matrix[i][j], last_state, frameshift_matrix[i][j]])

        last_state = current_direction_matrix[i][j]
        i -= 1

    path.reverse()
    return path, current_matrix[local_best_score_x][local_best_score_y] / max(local_best_score_x, 1)


class gene:
    def __init__(self, name, start, strand):
        self.name = name
        self.starts = [start]
        self.stops = []
        self.exon_starts = []
        self.exon_stops = []
        self.exon_frames = []
        self.intron_starts = []
        self.intron_stops = []
        self.strand = strand
        self.exon_global_frames = []
        self.gene_stops = []

    def __repr__(self):
        return f"{self.name}: starts: {str(self.starts)}, stops: {str(self.stops)}, exons: {str(self.exon_starts), str(self.exon_stops), str(self.exon_frames)}, introns: {str(self.intron_starts), str(self.intron_stops)}, gene_stops: {str(self.gene_stops)}"

    def sort(self):
        ### sort exons by position
        if self.strand == "+":
            self.exon_starts, self.exon_stops, self.exon_frames, self.exon_global_frames = zip(
                *sorted(zip(self.exon_starts, self.exon_stops, self.exon_frames, self.exon_global_frames)))
            self.exon_starts, self.exon_stops, self.exon_frames, self.exon_global_frames = list(self.exon_starts), list(
                self.exon_stops), list(self.exon_frames), list(self.exon_global_frames)
            self.intron_starts.sort()
            self.intron_stops.sort()
        elif self.strand == "-":
            self.exon_starts, self.exon_stops, self.exon_frames, self.exon_global_frames = zip(
                *sorted(zip(self.exon_starts, self.exon_stops, self.exon_frames, self.exon_global_frames),
                        reverse=True))
            self.exon_starts, self.exon_stops, self.exon_frames, self.exon_global_frames = list(self.exon_starts), list(
                self.exon_stops), list(self.exon_frames), list(self.exon_global_frames)

            self.intron_starts.sort(reverse=True)
            self.intron_stops.sort(reverse=True)

    def fill_introns(self):
        ### not all input annotations will indicate intron positions, so store all regions between consecutive exons as introns
        if self.strand == "+":
            self.sort()
            if len(self.intron_starts) == 0 and len(self.exon_starts) > 1:
                for i in range(len(self.exon_starts) - 1):
                    self.intron_starts.append(self.exon_stops[i] + 1)
                    self.intron_stops.append(self.exon_starts[i + 1] - 1)
        elif self.strand == "-":
            self.sort()
            if len(self.intron_starts) == 0 and len(self.exon_starts) > 1:
                for i in range(len(self.exon_starts) - 1):
                    self.intron_starts.append(self.exon_stops[i] - 1)
                    self.intron_stops.append(self.exon_starts[i + 1] + 1)


def parse_gtf(file, contigs):
    #### read all CDS features in a gtf into a dictionary indexed by contig/chromosome name
    #### requires gene_id to be specified in column 9 of gtf
    pos_genes = dict()
    neg_genes = dict()
    for contig in contigs.keys():
        pos_genes[contig] = dict()
        neg_genes[contig] = dict()
    for line in open(file):
        id = None
        if not line.startswith("#") and "\t" in line:
            tokens = line.strip().split("\t")
            for val in tokens[-1].split(";"):
                if "gene_id" in val:
                    id = val.replace("gene_id", "").replace(" ", "").replace('"', '')

            if tokens[6] == "+":

                if tokens[2] == "CDS":
                    if id not in pos_genes[tokens[0]].keys():
                        pos_genes[tokens[0]][id] = gene(id, tokens[3], "+")
                    frame = 0  # best guess is that it is frame 0 if not reported
                    if tokens[7] != ".":
                        frame = int(tokens[7])

                    coding_sequence = contigs[tokens[0]][int(tokens[3]) - 1 + frame:int(tokens[4]) + 3]
                    predicted_protein = Seq(coding_sequence).translate()
                    if "*" not in predicted_protein[
                                  :-2]:  # ignore bad inputs which have stop codons in positions other than the end

                        if len(predicted_protein) > 1 and predicted_protein[-2] == "*":
                            pos_genes[tokens[0]][id].gene_stops.append(int(tokens[4]))
                        pos_genes[tokens[0]][id].exon_starts.append(int(tokens[3]))
                        pos_genes[tokens[0]][id].exon_stops.append(int(tokens[4]))
                        pos_genes[tokens[0]][id].exon_frames.append(frame)
                        pos_genes[tokens[0]][id].exon_global_frames.append((int(tokens[3]) + frame) % 3)
                    else:
                        pass  # print(f"Ignoring exon at position {int(tokens[3])} due to in-frame stop codons.")

            elif tokens[6] == "-":
                if tokens[2] == "CDS":
                    if id not in neg_genes[tokens[0]].keys():
                        neg_genes[tokens[0]][id] = gene(id, tokens[4], "-")
                    frame = 0
                    if tokens[7] != ".":
                        frame = int(tokens[7])
                    coding_sequence = contigs[tokens[0]][int(tokens[3]) - 3:int(tokens[4]) - frame]

                    predicted_protein = Seq(coding_sequence).reverse_complement()
                    predicted_protein = predicted_protein.translate()
                    if "*" not in str(predicted_protein)[:-2]:
                        if len(predicted_protein) > 1 and predicted_protein[-2] == "*":
                            neg_genes[tokens[0]][id].gene_stops.append(int(tokens[3]))
                        neg_genes[tokens[0]][id].exon_starts.append(int(tokens[4]))
                        neg_genes[tokens[0]][id].exon_stops.append(int(tokens[3]))

                        neg_genes[tokens[0]][id].exon_frames.append(frame)

                        neg_genes[tokens[0]][id].exon_global_frames.append((len(contig) - int(tokens[4]) - frame) % 3)
                    else:
                        pass  # print(f"Ignoring exon at position {int(tokens[4])} due to in-frame stop codons.")

    for contig, genelist in pos_genes.items():
        pos_genes[contig] = {key: value for key, value in pos_genes[contig].items() if
                             len(value.exon_starts) > 0}  # throw out any genes where all exons were rejected due to stop codons
    for contig, genelist in pos_genes.items():
        for genename, geneval in genelist.items():
            geneval.fill_introns()
    for contig, genelist in neg_genes.items():
        neg_genes[contig] = {key: value for key, value in neg_genes[contig].items() if len(value.exon_starts) > 0}
    for contig, genelist in neg_genes.items():
        for genename, geneval in genelist.items():
            geneval.fill_introns()

    return pos_genes, neg_genes


def polish_ends(genes_found, contig):
    #### read all CDS features in a gtf into a dictionary indexed by contig/chromosome name
    #### requires gene_id to be specified in column 9 of gtf

    for i, val in enumerate(genes_found):
        if val != "":
            strand = val[0]
            gene = val[1]
            if len(gene) > 1:

                if strand == "+":
                    coding_sequence = contig[gene[0][0] - 1:gene[1][0] - 1]
                    predicted_protein = str(Seq(coding_sequence).translate())
                    if not predicted_protein.startswith("M"):  # anotation doesn't currently start with start codon
                        # try to find next start  coding after current start site within 30 amino acids
                        candidate_start_region_forward = str(Seq(contig[gene[0][0] - 1:min(gene[0][0] - 1 + 90,
                                                                                           len(contig) - 1, gene[1][
                                                                                               0] - 1)]).translate())
                        best_forward_offset = 100000
                        for offset in range(0, min(30, len(candidate_start_region_forward))):
                            if candidate_start_region_forward[offset] == "M":
                                best_forward_offset = offset  # stop as soon as you find a met
                                break
                            elif candidate_start_region_forward[offset] == "*":
                                break
                        # try to find next coding preceding current start position
                        candidate_start_region_backward = str(
                            Seq(contig[max(gene[0][0] - 1 - 90, 0):gene[0][0] + 2]).translate())
                        best_backward_offset = 100000
                        for offset in range(0, min(30, len(candidate_start_region_backward))):
                            if candidate_start_region_backward[
                                len(candidate_start_region_backward) - 1 - offset] == "M":
                                best_backward_offset = offset  # stop as soon as you find a met
                                break
                            elif candidate_start_region_backward[
                                len(candidate_start_region_backward) - 1 - offset] == "*":
                                break
                        if best_forward_offset <= best_backward_offset and best_forward_offset != 100000:
                            gene[0][0] = gene[0][0] + 3 * best_forward_offset
                            coding_sequence = contig[gene[0][0] - 1:gene[1][0] - 1]
                        elif best_backward_offset != 100000:
                            gene[0][0] = gene[0][0] - 3 * best_backward_offset
                            coding_sequence = contig[gene[0][0] - 1:gene[1][0] - 1]

                    coding_sequence = contig[gene[-2][0] + (3 - gene[-2][3]) % 3 - 1:gene[-1][0]]
                    predicted_protein = str(Seq(coding_sequence).translate())
                    if len(predicted_protein) > 0 and predicted_protein[-1] != "*":
                        candidate_stop_region_forward = str(Seq(contig[gene[-2][0] - 1 + (3 - gene[-2][3]) % 3 + int(
                            (gene[-1][0] - gene[-2][0]) / 3) * 3:min(gene[-1][0] + 90, len(contig) - 1)]).translate())
                        best_forward_offset = 100000
                        for offset in range(0, min(30, len(candidate_stop_region_forward))):
                            if candidate_stop_region_forward[offset] == "*":
                                best_forward_offset = offset  # stop as soon as you find a stop codon
                                break

                        if best_forward_offset != 100000:
                            gene[-1][0] = gene[-1][0] + best_forward_offset * 3

                elif strand == "-":
                    coding_sequence = contig[gene[1][0]:gene[0][0]]

                    predicted_protein = Seq(coding_sequence).reverse_complement()
                    predicted_protein = predicted_protein.translate()
                    if not predicted_protein.startswith("M"):  # anotation doesn't currently start with start codin
                        # try to find next start  coding after current start site within 30 amino acids

                        candidate_start_region_forward = str(Seq(contig[max(gene[0][0] - 90, 0, gene[1][0]):gene[0][
                            0]]).reverse_complement().translate())
                        best_forward_offset = 100000
                        for offset in range(0, min(30, len(candidate_start_region_forward))):
                            if candidate_start_region_forward[offset] == "M":
                                best_forward_offset = offset  # stop as soon as you find a met
                                break
                            elif candidate_start_region_forward[offset] == "*":
                                break

                        # try to find next coding preceding current start position
                        candidate_start_region_backward = str(Seq(contig[gene[0][0] - 3:min(gene[0][0] + 90,
                                                                                            len(contig) - 1)]).reverse_complement().translate())
                        best_backward_offset = 100000
                        for offset in range(0, min(30, len(candidate_start_region_backward))):
                            if candidate_start_region_backward[
                                len(candidate_start_region_backward) - 1 - offset] == "M":
                                best_backward_offset = offset  # stop as soon as you find a met
                                break
                            elif candidate_start_region_backward[
                                len(candidate_start_region_backward) - 1 - offset] == "*":
                                break
                        if best_forward_offset <= best_backward_offset and best_forward_offset != 100000:
                            gene[0][0] = gene[0][0] - 3 * best_forward_offset
                            coding_sequence = contig[gene[1][0]:gene[0][0]]
                        elif best_backward_offset != 100000:
                            gene[0][0] = gene[0][0] + 3 * best_backward_offset
                            coding_sequence = contig[gene[1][0]:gene[0][0]]
                            predicted_protein = str(Seq(coding_sequence).reverse_complement().translate())

                    coding_sequence = Seq(contig[gene[-1][0]:gene[-2][0] - (3 - gene[-2][3]) % 3]).reverse_complement()
                    predicted_protein = str(coding_sequence.translate())

                    if len(predicted_protein) > 0 and predicted_protein[-1] != "*":
                        exon_length = int(abs(gene[-1][0] - gene[-2][0]) / 3) * 3
                        candidate_stop_region_forward = str(Seq(contig[max(gene[-1][0] - 90, 0):gene[-2][0] - (
                                    3 - gene[-2][3]) % 3 - exon_length + 3]).reverse_complement().translate())
                        best_forward_offset = 100000
                        for offset in range(0, min(30, len(candidate_stop_region_forward))):
                            if candidate_stop_region_forward[offset] == "*":
                                best_forward_offset = offset  # stop as soon as you find a stop codon
                                break
                        if best_forward_offset != 100000:
                            gene[-1][0] = gene[-2][0] - exon_length - (
                                        3 - gene[-2][3]) % 3 - best_forward_offset * 3 + 1
    return genes_found


if __name__ == "__main__":
    main()
