
rule hisat2_build:
        input:
                "{sample}/ragtag/ragtag.scaffold.fasta"
        output:
                "{sample}/ragtag/ragtag.scaffold.fasta_hisat2_index.8.ht2"
        conda:
                os.path.join(config["base_directory"],"envs/main.yaml")
        log:
                "{sample}/logs/hisat2/hisat2_build.log"
        shell:
                "(hisat2-build {input} {input}_hisat2_index) 2> {log}"


rule hisat2:
        input:
                R1=(config["transcriptome_reads"]+"/{run}_paired_R1.fastq.gz").replace("//","/"),
                R2=(config["transcriptome_reads"]+"/{run}_paired_R2.fastq.gz").replace("//","/"),
                index="{sample}/ragtag/ragtag.scaffold.fasta_hisat2_index.8.ht2",
                genome="{sample}/ragtag/ragtag.scaffold.fasta"
        output:
                temp(os.path.join(config["scratch_directory"],"{sample}/illumina_sams/{run}.sam"))
        log:
                "{sample}/logs/hisat2/hisat2_{run}.log"
        conda:
                os.path.join(config["base_directory"],"envs/main.yaml")
        shell:
                "(hisat2 -1 {input.R1} -2 {input.R2} -x {input.genome}_hisat2_index  -S {output} --dta) 2> {log}"


rule hisat2_sam_to_bam:
        input:
                sam=os.path.join(config["scratch_directory"],"{sample}/illumina_sams/{run}.sam"),
        output:
                bam=temp("{sample}/transcriptome_bams/{run}.sorted.bam")
        conda:
                os.path.join(config["base_directory"],"envs/main.yaml")
        log:
                "{sample}/logs/hisat2/samtools_view_{run}.log"
        shell:
                "(samtools view -bh {input.sam} | samtools sort > {output.bam}) 2> {log}"


rule isoseq_minimap2:
        input:
                reads=os.path.join(config["transcriptome_isoseq_reads"],"{isoseq_run}.fastq.gz"),
                genome="{sample}/ragtag/ragtag.scaffold.fasta"
        output:
                temp(os.path.join(config["scratch_directory"],"{sample}/{isoseq_run}.sam"))
        conda:
                os.path.join(config["base_directory"],"envs/main.yaml")
        log:
                "{sample}/logs/minimap2/{isoseq_run}_minimap2.log"
        resources:
                mem_gb=128
        shell:
                "(minimap2 -ax splice:hq -uf -N 4 {input.genome} {input.reads} -o {output}) 2> {log}"


rule minimap2_sam_to_bam:
        input:
                os.path.join(config["scratch_directory"],"{sample}/{isoseq_run}.sam")
        output:
                temp("{sample}/transcriptome_isoseq_bams/{isoseq_run}.sorted.bam")
        conda:
                os.path.join(config["base_directory"],"envs/main.yaml")
        log:
                "{sample}/logs/minimap2/{isoseq_run}_samtools_view.log"
        shell:
                "(samtools view -bh {input} | samtools sort > {output}) 2> {log}"


rule stringtie_illumina:
        input:
                "{sample}/transcriptome_bams/{run}.sorted.bam"
        output:
                "{sample}/stringtie/{run}.gtf"
        conda:
                os.path.join(config["base_directory"],"envs/main.yaml")
        log:
                "{sample}/logs/stringtie/{run}_stringtie.log"
        shell:
                "(stringtie {input} -o {output}) 2> {log}"


rule stringtie_isoseq:
        input:
                "{sample}/transcriptome_isoseq_bams/{isoseq_run}.sorted.bam"
        output:
                "{sample}/stringtie/{isoseq_run}.gtf"
        conda:
                os.path.join(config["base_directory"],"envs/main.yaml")
        log:
                "{sample}/logs/stringtie/{isoseq_run}_stringtie.log"
        shell:
                "(stringtie {input} -o {output}) 2> {log}"


rule stringtie_merge:
        input:
                isoseq=lambda wildcards: expand("{sample}/stringtie/{chr2}.gtf",chr2=isoseq_runs, sample=wildcards.sample),
                illumina=lambda wildcards: expand("{sample}/stringtie/{chr3}.gtf",chr3=runs, sample=wildcards.sample)
        output:
                "{sample}/stringtie/merged.gtf"
        conda:
                os.path.join(config["base_directory"],"envs/main.yaml")
        log:
                "{sample}/logs/stringtie/stringtie_merge.log"
        params:
                folder="{sample}/stringtie"
        shell:
                "(stringtie --merge $(ls {params.folder}/*.gtf) -o {output}) 2> {log}"


rule rnaseq_gtf_to_cdna:
        input:
                gtf="{sample}/stringtie/merged.gtf",
                genome="{sample}/RepeatMasker/ragtag.scaffold.fasta.masked"
        output:
                "{sample}/rnaseq_TransDecoder/cdna.fa"
        conda:
                os.path.join(config["base_directory"],"envs/main.yaml")
        log:
                "{sample}/logs/rnaseq_TransDecoder/rnaseq_gtf_to_cdna.log"
        params:
                os.path.join(config["path_to_transdecoder"],"util/gtf_genome_to_cdna_fasta.pl")
        shell:
                "(perl {params} {input.gtf} {input.genome} > {output}) 2> {log}"


rule rnaseq_transdecoder_longorfs:
        input:
                cdna="{sample}/rnaseq_TransDecoder/cdna.fa"
        output:
                "{sample}/rnaseq_TransDecoder/output/done"
        params:
                exec=os.path.join(config["path_to_transdecoder"],"TransDecoder.LongOrfs"),
                dir="{sample}/rnaseq_TransDecoder/output/"
        conda:
                os.path.join(config["base_directory"],"envs/main.yaml")
        log:
                "{sample}/logs/rnaseq_TransDecoder/rnaseq_transdecoder_longorfs.log"
        shell:
                "({params.exec} -t {input.cdna} -m 40 -S -O {params.dir}; touch {output}) 2> {log}"


rule rnaseq_transdecoder_predict:
        input:
                cdna="{sample}/rnaseq_TransDecoder/cdna.fa",
                check="{sample}/rnaseq_TransDecoder/output/done"
        output:
                "{sample}/rnaseq_TransDecoder/output/cdna.fa.transdecoder.gff3"
        params:
                transdecoder=os.path.join(config["path_to_transdecoder"],"TransDecoder.Predict"),
                dir="{sample}/rnaseq_TransDecoder/output/",
        conda:
                os.path.join(config["base_directory"],"envs/main.yaml")
        log:
                "{sample}/logs/rnaseq_TransDecoder/rnaseq_transdecoder_predict.log"
        shell:
                "({params.transdecoder} -t {input.cdna}  --single_best_only --output_dir {params.dir}) 2> {log}"


rule rnaseq_gtf_to_gff3:
        input:
                "{sample}/stringtie/merged.gtf"
        output:
                "{sample}/stringtie/merged.gff3"
        params:
                transdecoder=os.path.join(config["path_to_transdecoder"],"util/gtf_to_alignment_gff3.pl")
        conda:
                os.path.join(config["base_directory"],"envs/main.yaml")
        log:
                "{sample}/logs/rnaseq_TransDecoder/rnaseq_gtf_to_gff3.log"
        shell:
                "(perl {params.transdecoder} {input} > {output}) 2> {log}"


rule rnaseq_transdecoder_cdna_to_genome_orf:
        input:
                transdecoder_gff3="{sample}/rnaseq_TransDecoder/output/cdna.fa.transdecoder.gff3",
                gff3="{sample}/stringtie/merged.gff3",
                cdna="{sample}/rnaseq_TransDecoder/cdna.fa"
        output:
                "{sample}/rnaseq_TransDecoder/transdecoder.gff3"
        conda:
                os.path.join(config["base_directory"],"envs/main.yaml")
        log:
                "{sample}/logs/rnaseq_TransDecoder/rnaseq_transdecoder_cdna_to_genome_orf.log"
        params:
                transdecoder=os.path.join(config["path_to_transdecoder"],"util/cdna_alignment_orf_to_genome_orf.pl")
        shell:
                "(perl {params.transdecoder} {input.transdecoder_gff3} {input.gff3} {input.cdna} > {output}) 2> {log}"


rule rnaseq_gff3_to_gtf:
        input:
                gff3="{sample}/rnaseq_TransDecoder/transdecoder.gff3",
                genome="{sample}/RepeatMasker/ragtag.scaffold.fasta.masked"
        output:
                "{sample}/rnaseq_TransDecoder/transdecoder.gtf"
        conda:
                os.path.join(config["base_directory"],"envs/main.yaml")
        log:
                "{sample}/logs/rnaseq_TransDecoder/rnaseq_gff3_to_gtf.log"
        params:
                transdecoder=os.path.join(config["path_to_transdecoder"],"util/gff3_gene_to_gtf_format.pl")
        shell:
                "(perl {params.transdecoder} {input.gff3} {input.genome} > {output} ) 2> {log}"


rule rnaseq_sort_transdecoder:
        input:
                "{sample}/rnaseq_TransDecoder/transdecoder.gtf"
        output:
                "{sample}/rnaseq_TransDecoder/transdecoder.sorted.gtf"
        shell:
                """awk '$1 ~ /^#/ {{print $0;next}} {{print $0 | "sort -k1,1 -k4,4n -k5,5n"}}' {input} | uniq > {output}"""


rule clean_transdecoder:
        input:
                "{sample}/rnaseq_TransDecoder/transdecoder.sorted.gtf"
        output:
                "{sample}/rnaseq_TransDecoder/transdecoder.sorted.clean.gtf"
        conda:
                os.path.join(config["base_directory"],"envs/main.yaml")
        params:
                script="scripts/clean_transdecoder.py"
        shell:
                "python {params.script} {input} {output} 50"
