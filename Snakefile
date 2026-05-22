configfile: "config.yaml"
import os

include: "rules/homology.smk"
include: "rules/repeat_masking.smk"
include: "rules/rnaseq_mapping.smk"
include: "rules/merge.smk"
include: "rules/busco.smk"


samples = glob_wildcards(os.path.join(config["genome_dir"],"{genome}.fasta"))[0]
runs = glob_wildcards(os.path.join(config["transcriptome_reads"],"{run}_paired_R1.fastq.gz"))[0]
isoseq_runs = glob_wildcards(os.path.join(config["transcriptome_isoseq_reads"],"{run}.fastq.gz"))[0]
print(samples)

rule all:
	input:
		bbmap=expand("{sample}/bbmap/{sample}.bbmap",sample=samples),
		ragtag_bbmap=expand("{sample}/bbmap/{sample}_ragtag.bbmap",sample=samples),
		transcripts=expand("{sample}/merged_annotations/merged_transcripts.fa",sample=samples),
		busco=expand("{sample}/busco/{type}",sample=samples,type=["genome","transcriptome","proteome"]),
		eggnog=expand("{sample}/eggnogmapper/",sample=samples),

rule bbmap:
	input:
		os.path.join(config["genome_dir"],"{sample}.fasta")
	output:
		"{sample}/bbmap/{sample}.bbmap"
	conda:
		os.path.join(config["base_directory"],"envs/main.yaml")
	shell:
		"stats.sh in={input} out={output}"


rule ragtag:
	input:
		contigs=os.path.join(config["genome_dir"],"{sample}.fasta"),
		reference=config["ragtag_reference"]
	output:
		fasta="{sample}/ragtag/ragtag.scaffold.fasta"
	params:
		folder="{sample}/ragtag/"
	conda:
		os.path.join(config["base_directory"],"envs/main.yaml")
	log:
		"{sample}/logs/ragtag/ragtag.log"
	shell:
		"(ragtag.py scaffold {input.reference} {input.contigs} -o {params.folder}) 2> {log}"


rule ragtag_bbmap:
	input:
		"{sample}/ragtag/ragtag.scaffold.fasta"
	output:
		"{sample}/bbmap/{sample}_ragtag.bbmap"
	conda:
		os.path.join(config["base_directory"],"envs/main.yaml")
	log:
		"{sample}/logs/bbmap/bbmap_ragtag.log"
	shell:
		"(stats.sh in={input} out={output}) 2> {log} "


rule braker3:
	input:
		genome="{sample}/RepeatMasker/ragtag.scaffold.fasta.masked",
		bams=["{sample}/"+val for val in expand("transcriptome_bams/{run}.sorted.bam",run=runs)]
	output:
		augustus="{sample}/braker3/augustus.hints.gtf",
	params:
		bam_folder="{sample}/transcriptome_bams",
		braker3=config["braker3_sif"],
		prot_seq=config["protein_database"],
		working_dir="{sample}/braker3",
		home_dir=config["base_directory"],
		species="{sample}"
	log:
		"{sample}/logs/braker3/braker3.log"
	resources:
		mem_gb=180
	threads:
		config["braker3_threads"]#this is necessary for very fragmented genomes which sometimes cause braker3 to break when run on 8 threads
	run:
		shell("( singularity exec --home {params.home_dir} -B {params.home_dir}:{params.home_dir} {params.braker3} braker.pl  --genome={input.genome} --prot_seq={params.prot_seq} --species={params.species} --bam=$(ls -m {params.bam_folder}/*.sorted.bam | tr -d '\n ')  --workingdir={params.working_dir} --threads {threads}) 2> {log}")


rule eggnog:
        input:
                "{sample}/merged_annotations/merged_proteins_fixstops.fa"
        params:
                data_dir=config["eggnogmapper_data"]
        output:
                "{sample}/eggnogmapper/"
        conda:
                os.path.join(config["base_directory"],"envs/eggnog.yaml")
        log:
                "{sample}/logs/eggnogmapper.log"
        shell:
                '''(emapper.py -i {input} --data_dir {params.data_dir} -o {output} --override --dbmem --cpu 10) 2> {log}'''

