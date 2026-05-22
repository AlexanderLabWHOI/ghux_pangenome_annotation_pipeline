
rule merge:
        input:
                homology="{sample}/homology_TransDecoder/transdecoder.sorted.gtf",
                rnaseq="{sample}/rnaseq_TransDecoder/transdecoder.sorted.clean.gtf",
                braker3="{sample}/braker3/augustus.hints.gtf",
                genome="{sample}/RepeatMasker/ragtag.scaffold.fasta.masked"
        output:
                temp("{sample}/merged_annotations/merged.gtf.tmp")
        params:
                script="scripts/merge_annotations.py"
        conda:
                os.path.join(config["base_directory"],"envs/eggnog.yaml")
        shell:
                "python {params.script} {input.genome} {input.homology} {input.rnaseq} {input.braker3} {output}"


rule clean_merge:
        input:
                gtf="{sample}/merged_annotations/merged.gtf.tmp",
                genome="{sample}/RepeatMasker/ragtag.scaffold.fasta.masked"
        output:
                "{sample}/merged_annotations/merged.gtf"
        log:
                "{sample}/logs/merge/clean_merge.log"
        params:
                script="scripts/clean_proteins.py"
        conda:
                os.path.join(config["base_directory"],"envs/eggnog.yaml")
        shell:
                "(gffread {input.gtf} -y {input.gtf}.aa.temp -g {input.genome}; python {params.script} {input.gtf}.aa.temp {input.gtf} {output}) 2> {log}"


rule predict_final_transcripts:
        input:
                genome="{sample}/RepeatMasker/ragtag.scaffold.fasta.masked",
                gtf="{sample}/merged_annotations/merged.gtf"
        output:
                "{sample}/merged_annotations/merged_transcripts.fa"
        log:
                "{sample}/logs/merge/predict_final_transcripts.log"
        conda:
                os.path.join(config["base_directory"],"envs/main.yaml")
        shell:
                "(gffread {input.gtf} -w {output} -g {input.genome}) 2> {log}"


rule predict_final_proteins:
        input:
                genome="{sample}/RepeatMasker/ragtag.scaffold.fasta.masked",
                gtf="{sample}/merged_annotations/merged.gtf"
        output:
                "{sample}/merged_annotations/merged_proteins.fa"
        log:
                "{sample}/logs/merge/predict_final_proteins.log"
        conda:
                os.path.join(config["base_directory"],"envs/main.yaml")
        shell:
                "(gffread {input.gtf} -y {output} -g {input.genome}) 2> {log}"


rule fix_stops: #gffread encodes stops as . but this causes errors in eggnog and orthofinder which both require *
        input:
                "{sample}/merged_annotations/merged_proteins.fa"
        output:
                "{sample}/merged_annotations/merged_proteins_fixstops.fa"
        shell:
                '''cat {input} | sed "s/\.$/*/g" > {output}'''
