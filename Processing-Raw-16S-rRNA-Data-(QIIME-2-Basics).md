This tutorial is adapted from: [[Amplicon SOP v2 (qiime2 2018.6) · LangilleLab/microbiome_helper Wiki](https://github.com/LangilleLab/microbiome_helper/wiki/Amplicon-SOP-v2-(qiime2-2018.6))]

## Installing required tools

### Micobiome Helper VirtualBox

Please download the VirtualBox and then download the MicrobiomeHelper. Follow the instructions on installation and importing. 

### FASTQC and QIIME 2 and cutadapt

Both tools are conveniently pre-installed in the Vbox.

## Download files

This workflow assumes that the input is raw paired-end MiSeq data in demultiplexed FASTQ format. The filenames are expected to look like this: `105CHE6WT_S325_L001_R1_001.fastq.gz`, where each field separated by an `_` character corresponds to: (1) the sample name, (2) the sample# on the run, (3) the lane number, (4) the read number (R1 = forward, R2 = reverse), and (5) the set number.

Often you will need to re-name your files to match this syntax. However, QIIME 2 accepts many different formats so if your files are not already in this format (e.g. not demultiplexed) you would just need to use slightly different commands for importing your data.

We have provided the raw paired-end MiSeq data here:

```bash
#open terminal
cd Desktop
mkdir working_directory #make a working directory
cd working_directory #go into working directory, this workflow will assume you will be working out of this directory. 

#download raw sequence files and metadata onto your VBox Desktop

#take a look at the downloaded files
ls qiime2_tutorial_files

#move metadata file out of folder with raw reads and into working directory
mv qiime2_tutorial_files/metadata.tsv .
```