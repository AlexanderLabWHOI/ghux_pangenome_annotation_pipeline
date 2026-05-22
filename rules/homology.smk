rule homology_minimap2:
        input:
                genome="{sample}/ragtag/ragtag.scaffold.fasta",
                transcriptome=config["reference_transcriptome"]
        output:
                temp("{sample}/homology/homology.sam")
        conda:
                os.path.join(config["base_directory"],"envs/main.yaml")
        log:
                "{sample}/logs/homology/homology_minimap2.log"
        shell:
                "(minimap2 -ax splice:hq -uf -N 4 {input.genome} {input.transcriptome} -o {output}) 2> {log}"


rule homology_sam_to_bam:
        input:
                "{sample}/homology/homology.sam"
        output:
                "{sample}/homology/homology.sorted.bam"
        conda:
                os.path.join(config["base_directory"],"envs/main.yaml")
        log:
                "{sample}/logs/homology/homology_minimap2_to_sorted_bam.log"
        shell:
                "(samtools view -bh {input} | samtools sort > {output}) 2> {log}"


rule homology_stringtie:
        input:
                "{sample}/homology/homology.sorted.bam"
        output:
                "{sample}/homology/homology.stringtie.gtf"
        conda:
                os.path.join(config["base_directory"],"envs/main.yaml")
        log:
                "{sample}/logs/homology/homology_stringtie.log"
        shell:
                "(stringtie {input} -o {output}) 2> {log}"


rule transdecoder_gtf_to_cdna:
	input:
		gtf="{sample}/homology/homology.stringtie.gtf",
		genome="{sample}/RepeatMasker/ragtag.scaffold.fasta.masked"
	output:
		"{sample}/homology_TransDecoder/cdna.fa"
	conda:
		os.path.join(config["base_directory"],"envs/main.yaml")
	log:
		"{sample}/logs/homology_TransDecoder/homology_gtf_to_cdna.log"
	params:
		transdecoder=os.path.join(config["path_to_transdecoder"],"util/gtf_genome_to_cdna_fasta.pl")
	shell:
		"(perl {params.transdecoder} {input.gtf} {input.genome} > {output}) 2> {log}"


rule homology_transdecoder_longorfs:
	input:
		"{sample}/homology_TransDecoder/cdna.fa"
	output:
		"{sample}/homology_TransDecoder/output/done"
	conda:
		os.path.join(config["base_directory"],"envs/main.yaml")
	params:
		folder="{sample}/homology_TransDecoder/output/",
		transdecoder=os.path.join(config["path_to_transdecoder"],"TransDecoder.LongOrfs")
	log:
		"{sample}/logs/homology_TransDecoder/homology_transdecoder_longorfs.log"
	shell:
		"({params.transdecoder} -t {input} -m 40 -S -O {params.folder}; touch {output}) 2> {log}"


rule homology_transdecoder_predict:
	input:
		#dir="{sample}/homology_TransDecoder/output/",
		cdna="{sample}/homology_TransDecoder/cdna.fa",
		check="{sample}/homology_TransDecoder/output/done"
	output:
		"{sample}/homology_TransDecoder/output/cdna.fa.transdecoder.gff3"
	conda:
		os.path.join(config["base_directory"],"envs/main.yaml")
	params:
		transdecoder=os.path.join(config["path_to_transdecoder"],"TransDecoder.Predict"),
		dir="{sample}/homology_TransDecoder/output/"
	log:
		"{sample}/logs/homology_TransDecoder/homology_transdecoder_predict.log"
	shell:
		"({params.transdecoder} -t {input.cdna}  --single_best_only --output_dir {params.dir}) 2> {log}"


rule homology_gtf_to_gff3:
	input:
		"{sample}/homology/homology.stringtie.gtf"
	output:
		"{sample}/homology/homology.stringtie.gff3"
	conda:
		os.path.join(config["base_directory"],"envs/main.yaml")
	params:
		transdecoder=os.path.join(config["path_to_transdecoder"],"util/gtf_to_alignment_gff3.pl")
	log:
		"{sample}/logs/homology_TransDecoder/homology_gtf_to_gff3.log"
	shell:
		"(perl {params.transdecoder} {input} > {output}) 2> {log}"


rule homology_transdecoder_cdna_to_genome_orf:
	input:
		transdecoder_gff3="{sample}/homology_TransDecoder/output/cdna.fa.transdecoder.gff3",
		gff3="{sample}/homology/homology.stringtie.gff3",
		cdna="{sample}/homology_TransDecoder/cdna.fa"
	output:
		"{sample}/homology_TransDecoder/transdecoder.gff3"
	conda:
		os.path.join(config["base_directory"],"envs/main.yaml")
	log:
		"{sample}/logs/homology_TransDecoder/homology_transdecoder_cdna_to_genome_orf.log"
	params:
		transdecoder=os.path.join(config["path_to_transdecoder"],"util/cdna_alignment_orf_to_genome_orf.pl")
	shell:
		"(perl {params.transdecoder} {input.transdecoder_gff3} {input.gff3} {input.cdna} > {output}) 2> {log}"


rule homology_gff3_to_gtf:
	input:
		gff3="{sample}/homology_TransDecoder/transdecoder.gff3",
		genome="{sample}/RepeatMasker/ragtag.scaffold.fasta.masked"
	output:
		"{sample}/homology_TransDecoder/transdecoder.gtf"
	conda:
		os.path.join(config["base_directory"],"envs/main.yaml")
	log:
		"{sample}/logs/homology/TransDecoder/homology_gff3_to_gtf.log"
	params:
		transdecoder=os.path.join(config["path_to_transdecoder"],"util/gff3_gene_to_gtf_format.pl")
	shell:
		"(perl {params.transdecoder} {input.gff3} {input.genome} > {output} ) 2> {log}"


rule homology_sort_transdecoder:
	input:
		"{sample}/homology_TransDecoder/transdecoder.gtf"
	output:
		"{sample}/homology_TransDecoder/transdecoder.sorted.gtf"
	shell:
		"""awk '$1 ~ /^#/ {{print $0;next}} {{print $0 | "sort -k1,1 -k4,4n -k5,5n"}}' {input} | uniq > {output}"""

