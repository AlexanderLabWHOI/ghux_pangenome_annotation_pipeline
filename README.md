# *Gephyrocapsa huxleyi* gene prediction pipeline

This repository specifies a snakemake pipeline used in the Alexander lab for gene prediction of several genomes in the genus *Gephyrocapsa*. It integrates evidence from a reference same-genus transcriptome, a eukaryotic protein database, as well as both short- and long-read sequencing data.  Running this pipeline requires the following steps:

* Assemble any eukaryotic genomes of interest, for example using SPAdes
* Download short- and long-read transcriptome sequencing data specific to your organism of interest
* Download a genome reference for your organism of interest to use for scaffolding
* Install the genome scaffolding tool [RagTag](https://github.com/malonge/RagTag)
* Install snakemake (I used v7, but any version with the --use-conda flag should work for solving the environments)
* Install the container tool singularity
* Download the [BRAKER3 singularity container](https://hub.docker.com/r/teambraker/braker3)
* Download the [BUSCO singularity container](https://busco.ezlab.org/)
* Download the [RepeatModeler singularity container](https://github.com/Dfam-consortium/TETools)
* Install [GFFRead](https://github.com/gpertea/gffread)
* Install [RepeatMasker](https://www.repeatmasker.org/)
* Install [TransDecoder and RMBlast](https://github.com/TransDecoder/TransDecoder)
* Download reference proteomes such as the Marine Microbial Eukaryotic Transcriptome Sequencing Project
* Download the [eggNOG database](http://eggnog5.embl.de/)
* Modify config.yaml to specify the location of your genomes, reads and executables.

The pipeline is illustrated below for a single-sample dataset:

<p align="center">

<img src="/dag.png" width="900"/>

</p>

