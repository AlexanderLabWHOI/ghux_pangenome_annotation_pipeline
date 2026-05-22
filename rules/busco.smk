rule busco_genome:
        input:
                "{sample}/RepeatMasker/ragtag.scaffold.fasta.masked"
        output:
                "{sample}/busco/genome"
        params:
                home_dir=config["base_directory"],
                busco_sif=config["busco_sif"]
        log:
                "{sample}/logs/busco/busco_genome.log"
        shell:
                "(singularity exec --home {params.home_dir} -B {params.home_dir}:{params.home_dir} {params.busco_sif} busco -m genome -i {input} -o {output} -l eukaryota_odb10 -f ) 2> {log}"

rule busco_proteome:
        input:
                "{sample}/merged_annotations/merged_proteins.fa"
        output:
                "{sample}/busco/proteome"
        params:
                home_dir=config["base_directory"],
                busco_sif=config["busco_sif"]
        log:
                "{sample}/logs/busco/busco_proteome.log"
        shell:
                "(singularity exec --home {params.home_dir} -B {params.home_dir}:{params.home_dir} {params.busco_sif} busco -m proteome -i {input} -o {output} -l eukaryota_odb10 -f ) 2> {log}"

rule busco_transcriptome:
        input:
                "{sample}/merged_annotations/merged_transcripts.fa"
        output:
                "{sample}/busco/transcriptome"
        params:
                home_dir=config["base_directory"],
                busco_sif=config["busco_sif"]
        log:
                "{sample}/logs/busco/busco_transcriptome.log"
        shell:
                "(singularity exec --home {params.home_dir} -B {params.home_dir}:{params.home_dir} {params.busco_sif} busco -m transcriptome -i {input} -o {output} -l eukaryota_odb10 -f ) 2> {log}"
