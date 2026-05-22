
rule RepeatModeler:
        input:
                "{sample}/ragtag/ragtag.scaffold.fasta"
        output:
                out="{sample}/RepeatModeler/{sample}.out",
                families="{sample}-families.fa"
        threads:
                20
        params:
                repeatmodeler=config["path_to_repeatmodeler_sif"],
                name="{sample}",
                home_dir=config["base_directory"],
        resources:
                mem_gb=128
        log:
                database_log="{sample}/logs/RepeatModeler/RepeatModeler_build_database.log",
                repeatmodeler_log="{sample}/logs/RepeatModeler/RepeatModeler.log"
        run:
                shell("(singularity exec --home {params.home_dir} -B {params.home_dir}:{params.home_dir} {params.repeatmodeler} BuildDatabase -name {params.name} {params.home_dir}/{input} ) 2> {log.database_log}")
                shell("( singularity exec --home {params.home_dir} -B {params.home_dir}:{params.home_dir} {params.repeatmodeler} RepeatModeler "
                " -database {params.name} -threads {threads} -LTRStruct > {output.out} ) 2> {log.repeatmodeler_log} ")


rule move_RepeatModeler:
        input:
                "{sample}-families.fa"
        output:
                "{sample}/RepeatModeler/{sample}-families.fa"
        params:
                "{sample}"
        run:
                shell("mv {params}.* {params}/RepeatModeler/")
                shell("mv {params}-rmod* {params}/RepeatModeler/")
                shell("mv {params}-families* {params}/RepeatModeler/")


rule RepeatMasker:
        input:
                families="{sample}/RepeatModeler/{sample}-families.fa",
                fasta="{sample}/ragtag/ragtag.scaffold.fasta"
        output:
                genome="{sample}/RepeatMasker/ragtag.scaffold.fasta.masked"
        params:
                dir="{sample}/RepeatMasker/",
                lib="{sample}/RepeatModeler/{sample}",
                exec=config["path_to_repeatmasker"],
                rmblast=config["rmblast_dir"]
        conda:
                os.path.join(config["base_directory"],"envs/main.yaml")
        log:
                "{sample}/logs/RepeatMasker/RepeatMasker.log"
        shell:
                "({params.exec} -s -lib {input.families} -dir {params.dir} -e ncbi -gff -xsmall {input.fasta} -rmblast_dir {params.rmblast}) 2> {log}"

