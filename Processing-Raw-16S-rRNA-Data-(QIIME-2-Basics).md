This tutorial is adapted from: [[Amplicon SOP v2 (qiime2 2018.6) · LangilleLab/microbiome_helper Wiki](https://github.com/LangilleLab/microbiome_helper/wiki/Amplicon-SOP-v2-(qiime2-2018.6))]

The dataset included for this tutorial was originally for a study that compared how different microbial-based products would affect the gut microbial composition compared to antibiotic treatment. Originally 158 chicken cecal content samples were used for this project; for simplicity, only 10 samples were used in this tutorial dataset. **Samples were sequenced by capturing the V4/V5 hypervariable region of the 16S rRNA gene to capture bacterial taxonomic groups**

For your interest and further reading, this is the study published in Animal Microbiome: https://rdcu.be/cZlog

## Notes:
* Please follow the steps and commands below. Lines noted with "#" are comments or notes that explain code. To avoid confusion, copy and paste the commands line by line. If you encounter errors, you may have to type it manually. 
* Copy and paste keyboard shortcuts do not work on Microbiome Helper since it is Linux

## Installing required tools

### Micobiome Helper VirtualBox

Please download the VirtualBox and then download the MicrobiomeHelper v0.4.

VirtualBox: https://www.virtualbox.org/wiki/Downloads

MicrobiomeHelper v0.4: https://github.com/LangilleLab/microbiome_helper/wiki/Microbiome-Helper-Virtual-Box 

The tutorial requires you to download and install an Ubuntu Desktop virtual box. This is an operating system that effectively sits on top of another operating system (e.g. Windows or MacOS) and appears in its own window. Within this virtual box, you will open terminals that will enable you to enter Linux commands, including the commands used in the tutorial.

### FASTQC and QIIME 2 and cutadapt

All tools are conveniently pre-installed in the Vbox.

```bash
#activate qiime2 and stand-alone cutadapt 
source activate qiime2-2018.6
```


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
wget https://github.com/ParkinsonLab/16S_rRNA_analysis_tutorials/releases/download/files_for_tutorial/qiime2_tutorial_files.zip 
#unzip
unzip qiime2_tutorial_files.zip 

#take a look at the downloaded files
ls qiime2_tutorial_files

#move metadata file out of folder with raw reads and into working directory
mv qiime2_tutorial_files/metadata.tsv .
```
## **1. First steps**

Note: If the commands don’t work, try removing the “\” and just keep one space between each “option”. The “\” means a continuation of the command, used to keep commands visually clean in this workflow.  

### **1.1 Format metadata file**

Normally, you have to create and format the metadata file in a google spreadsheet and save as a TSV file. The only required column is the sample id column, which should be first. All other columns should correspond to sample metadata. Here we have provided you the metadata file.

### **1.2 Inspect read quality**

Run FastQC to allow manual inspection of sequence quality across raw reads. This is important as a sanity check that your reads are of reasonable quality and to determine how your reads should be trimmed in downstream steps. This is an important step for identifying outlier samples with especially low quality, read sizes, read depth, and other metrics. In particular, you'll want to determine at what length the reads can be trimmed so that low quality bases near the end of the reads are discarded while sufficient reads remain overlapping between the forward and reverse reads. 

You can run FastQC with this command:

```bash
#make output directory first for fastqc
mkdir fastqc_out

#run fastqc on each file that ends with .fastq.gz and output into fastqc_out/
#this will make a report for each individual file
fastqc -t 4 qiime2_tutorial_files/*.fastq.gz -o fastqc_out/
```

Individual html reports can be found in the FASTQC output directory. You can view the reports in a web-browser. The most important reason to visualize this report is to ensure that your samples are of high-quality (based largely on whether the per-base quality is >30 across most of the reads) and that there are no outlier samples.

### 1.3 Trim primers

Screen out reads that do not begin with primer sequence and remove primer sequence from reads using [[cutadapt](http://cutadapt.readthedocs.io/en/stable/guide.html)]. 

The below primers correspond to the 16S V4-V5 region (Bacteria-specific primer set).

```bash
#make folder to store trimmed reads
mkdir primer_trimmed_fastqs

#trim reads
parallel --link --jobs 4 \
  'cutadapt \
    --pair-filter any \
    --no-indels \
    --discard-untrimmed \
    -g GTGCCAGCMGCCGCGGTAA \
    -G CCGYCAATTYMTTTRAGTTT \
    -o primer_trimmed_fastqs/{1/} \
    -p primer_trimmed_fastqs/{2/} \
    {1} {2} \
    > primer_trimmed_fastqs/{1/}_cutadapt_log.txt' \
  ::: qiime2_tutorial_files/*_R1_*.fastq.gz ::: qiime2_tutorial_files/*_R2_*.fastq.gz

#Each sample's logfile created above can be parsed to put the counts of passing reads into a single table
parse_cutadapt_logs.py -i primer_trimmed_fastqs/*log.txt

#remove intermediate cutadapt files
rm primer_trimmed_fastqs/*log.txt
```

Note: Since we are using qiime2-2018.6, we are using the cutadapt tool to trim primers before importing the reads as a qiime2 artifact. If using the later qiime2 versions, you would be trimming primers with their cutadapt plug-in after importing the reads as a qiime2 artifact. This is due to qiime2-2018.6 cutadapt plugin not having the “discard-untrimmed” option. This option removes reads that do not start with primer sequence. 

```bash
#example command if using later qiime2 versions
#you would run this after importing raw reads to qiime2 artifact
qiime cutadapt trim-paired \
   --i-demultiplexed-sequences reads.qza \
   --p-front-f GTGCCAGCMGCCGCGGTAA \
   --p-front-r CCGYCAATTYMTTTRAGTTT \
   --p-discard-untrimmed \
   --p-no-indels \
   --o-trimmed-sequences reads_trimmed.qza
```

### **1.4 Import FASTQs as QIIME 2 artifact**

To standardize QIIME 2 analyses and to keep track of provenance (i.e. a list of what commands were previously run to produce a file) a special format is used for all QIIME 2 input and output files called an "artifact" (with the extension QZA). The first step is to import the raw reads as a QZA file.

```bash
#import raw reads as qza file
qiime tools import \
   --type SampleData[PairedEndSequencesWithQuality] \
   --input-path primer_trimmed_fastqs/ \
   --output-path reads_trimmed.qza \
   --source-format CasavaOneEightSingleLanePerSampleDirFmt

#make directory for visualization files
mkdir qzv_files

#summarize and visualize the qza file
qiime demux summarize --i-data reads_trimmed.qza --o-visualization qzv_files/reads_trimmed.qzv
```

All of the FASTQs are now in the single artifact file `reads_trimmed.qza`. This file format can be a little confusing at first, but it is actually just a zipped folder. We can visualize the QZV file in ([https://view.qiime2.org/](https://view.qiime2.org/)). Simply click and drag your QZV file from your folder to the website. 

## 2. Denoising the reads into amplicon sequence variants

At this stage the main 2 pipelines you can use are based on either [[deblur](https://github.com/biocore/deblur)] or [[DADA2](https://benjjneb.github.io/dada2/tutorial.html)]. Below we will describe the commands for running deblur because it is faster than DADA2. See [[here](https://github.com/LangilleLab/microbiome_helper/wiki/QIIME2-DADA2-Quick-Reference)] if you are interested in running DADA2.

### 2.1 Join paired-end reads

Currently deblur doesn't support unjoined paired-end reads. Forward and reverse reads can be joined with [[VSEARCH](https://github.com/torognes/vsearch)].

```bash
qiime vsearch join-pairs --i-demultiplexed-seqs reads_trimmed.qza \
                         --o-joined-sequences reads_trimmed_joined.qza

#summarize and visualize the qza file
qiime demux summarize --i-data reads_trimmed_joined.qza --o-visualization qzv_files/reads_trimmed_joined.qzv
```

### 2.2 Filter out low-quality reads

This command will filter out low-quality reads based on the default options.

```bash
qiime quality-filter q-score-joined --i-demux reads_trimmed_joined.qza \
                                    --o-filter-stats filter_stats.qza \
                                    --o-filtered-sequences reads_trimmed_joined_f.qza

#summarize and visualize the qza file
qiime demux summarize --i-data reads_trimmed_joined_f.qza --o-visualization qzv_files/reads_trimmed_joined_f.qzv
```

### 2.3 Running deblur to assign ASVs

Run the [[deblur](https://github.com/biocore/deblur)] workflow to correct reads and get amplicon sequence variants (ASVs). We will later generate operational taxonomic units (OTUs) and perform downtream analyses based on OTU counts at the end of this tutorial to compare it to the ASV approach. 

Note that the below command will retain singletons, which would have been filtered out unless we set `--p-min-reads 1`, and is for 16S sequences only. 

Use “qzv_files/reads_trimmed_joined_f.qzv” (Interactive Quality Plot tab) in order to select a length to trim back to that maintains the largest/acceptable quantity of reads. These interactive plots can be used to determine if there is a drop in quality at some point in your sequences, which can help you with choosing trimming parameters. **Quality scores generally should not drop below 20-30. If quality profiles are good, we still generally need to trim the last 10 nucleotides.**

Finally, input that length in the deblur option `--p-trim-length`below and run the command.

**Hint: X should be at least 300 or more. Be careful not to put an integer that is longer than your actual sequences. Do not forget to trim at least 10 nucleotides even if quality scores are good.**

```bash
#run denoising pipe
qiime deblur denoise-16S --i-demultiplexed-seqs reads_trimmed_joined_f.qza \
                         --p-trim-length X \
                         --p-sample-stats \
                         --p-jobs-to-start 4 \
                         --p-min-reads 1 \
                         --output-dir deblur_output
```

### 2.4 Summarize deblur table

Once a denoising pipeline has been run you can summarize the output table with the below command, which will create a visualization artifact for you to view. 

```bash
#summarize output table.qza and create visualization artifact
qiime feature-table summarize \
   --i-table deblur_output/table.qza \
   --o-visualization qzv_files/deblur_table.qzv
```

****

**Ensure that sufficient reads have been retained after running deblur**. This denoising tool filters out reads that either do match to known noise or that do not match with low similarity to the expected amplicon region. If your samples have very low depth after running deblur (compared to the input read depth) this could be a red flag that either you ran the tool incorrectly, you have a lot of noise in your data, or that deblur is inappropriate for your dataset. You can also use this visualization to decide how to filter your table later on. 

## 3. Build quick phylogeny with [[FastTree](http://www.microbesonline.org/fasttree/)]

### 3.1 Making multiple-sequence alignment

We'll need to make a multiple-sequence alignment of the ASVs before running FastTree. We'll use [[MAFFT](https://mafft.cbrc.jp/alignment/software/)] to make a *de novo* multiple-sequence alignment of the ASVs.

```bash
#make folder for output files
mkdir tree_out

#run mafft
qiime alignment mafft --i-sequences deblur_output/representative_sequences.qza \
                      --p-n-threads 4 \
                      --o-alignment tree_out/rep_seqs_aligned.qza
```

### 3.2 Filtering multiple-sequence alignment

Variable positions in the alignment need to be masked before FastTree is run, which can be done with this command:

```bash
qiime alignment mask --i-alignment tree_out/rep_seqs_aligned.qza \
                     --o-masked-alignment tree_out/rep_seqs_aligned_masked.qza
```

### 3.3 Running FastTree

Finally FastTree can be run on this masked multiple-sequence alignment.

```bash
qiime phylogeny fasttree --i-alignment tree_out/rep_seqs_aligned_masked.qza \
                         --p-n-threads 4 \
                         --o-tree tree_out/rep_seqs_aligned_masked_tree.qza
```

FastTree returns an unrooted tree. One basic way to add a root to a tree is to add it add it at the midpoint of the largest tip-to-tip distance in the tree, which is done with this command:

```bash
qiime phylogeny midpoint-root --i-tree tree_out/rep_seqs_aligned_masked_tree.qza \
                              --o-rooted-tree tree_out/rep_seqs_aligned_masked_tree_rooted.qza
```

## 4. Run taxonomic classification

### 4.1 Assign taxonomy

There are a number of taxonomy classifiers that you can use with the qiime2 feature classifier. For the purposes of this tutorial, we will use one that won’t require too much memory. Download the Naive Bayes classifier trained on Greengenes 13-8 99% OTUs **full-length sequences**. Think about what classifier you could use to make this step more accurate? Is using a full-length reference database the best option for your reads?

```bash
wget https://data.qiime2.org/2018.6/common/gg-13-8-99-nb-classifier.qza

qiime feature-classifier classify-sklearn --i-reads deblur_output/representative_sequences.qza \
                                          --i-classifier gg-13-8-99-nb-classifier.qza\
                                          --p-n-jobs 4 \
                                          --o-classification taxonomy.qza
                   
#as with all QZA files, you can export the output file to take a look at the classifications and confidence scores
#note: it will output a TSV file not a QZV file into a newly made directory taxa/
qiime tools export taxonomy.qza --output-dir taxa/
```

## 5. Analysis of output files with qiime2 plug ins

The following will be using qiime2 plug-ins for downstream analysis. 

### 5.1 Generate rarefaction curves

A key quality control step is to plot rarefaction curves for all of your samples to determine if you performed sufficient sequencing. The below command will generate these plots (X is a placeholder for the maximum depth in your dataset, which you can determine by looking at qzv_files/deblur_table.qzv).

Hint: Find the sample with the highest sampling depth. X is that sample's sampling depth. 

```bash
qiime diversity alpha-rarefaction --i-table deblur_output/table.qza \
                                  --p-max-depth X \
                                  --p-steps 20 \
                                  --i-phylogeny tree_out/rep_seqs_aligned_masked_tree_rooted.qza \
                                  --o-visualization qzv_files/rarefaction_curves.qzv
```

### 5.2 Generate stacked barchart of taxonomic relative abundances

Plot interactive stacked bar-charts of the taxonomic abundances across samples.

The following plots each individual sample by default:

```bash
qiime taxa barplot --i-table deblur_output/table.qza \
                   --i-taxonomy taxonomy.qza \
                   --m-metadata-file metadata.tsv \
                   --o-visualization qzv_files/barplot.qzv
```

The visualizer allows for you to label the samples according to their metadata types, but the plots are not summed together according to their metadata, so we have to rerun the above command after running a new command first to group the samples by metadata - this creates a new feature table (you have to do this for each metadata category) which becomes the new input for the above same taxa barplot command (again, run each time for each metadata category). Note: The only category of interest for this dataset is treatment. 

```bash
qiime feature-table group --i-table deblur_output/table.qza \
                          --p-axis sample \
                          --p-mode sum \
                          --m-metadata-file metadata.tsv \
                          --m-metadata-column treatment \ 
                          --o-grouped-table deblur_output/table_trt.qza

qiime taxa barplot --i-table deblur_output/table_trt.qza \
                   --i-taxonomy taxonomy.qza \
                   --m-metadata-file metadata.tsv \
                   --o-visualization qzv_files/barplot_trt.qzv
```

### 5.3 Calculating diversity metrics and generating ordination plots

Common alpha and beta-diversity metrics can be calculated with a single command in QIIME2. In addition, ordination plots (such as PCoA plots for weighted UniFrac distances) will be generated automatically as well. This command will also rarefy all samples to the sample sequencing depth before calculating these metrics (X is a placeholder for the lowest *reasonable* sample depth; samples with depth below this cut-off will be excluded).

Hint: Find the sample with the lowest sampling depth. X is that sample's sampling depth. 

```bash
qiime diversity core-metrics-phylogenetic --i-table deblur_output/table.qza \
                                          --i-phylogeny tree_out/rep_seqs_aligned_masked_tree_rooted.qza \
                                          --p-sampling-depth X \
                                          --m-metadata-file metadata.tsv \
                                          --p-n-jobs 4 \
                                          --output-dir diversity
```

You can then produce an alpha-diversity Shannon metric boxplot comparing the different categories in your metadata file using the following command (note that all the individual Shannon values for each sample are inside the shannon_vector.qza input file, if you wish to see them, and QIIME2 has many different metrics if you wish to use them).

```bash
qiime diversity alpha-group-significance --i-alpha-diversity diversity/shannon_vector.qza \
                                         --m-metadata-file metadata.tsv \
                                         --o-visualization diversity/shannon_compare_groups.qzv
```

Using the same command above, you can turn any of the vector QZA files to a QZV file to visualize on QIIME2 View website (https://view.qiime2.org/). Try making a QZV file for "observed_features_vector.qza" to visualize the Observed index for each treatment group. 

### 5.4 ****Identifying differentially abundant features with ANCOM****

[[ANCOM](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4450248/)] is one method to test for difference in the relative abundance of features between sample groupings. It is a compositional approach that makes no assumptions about feature distributions. However, it requires that all features have non-zero abundances so a pseudocount of 1 first needs to be added. This is because that the log-ratio transformation, by its nature, fails if the input data contain any zero values.

```bash
qiime composition add-pseudocount --i-table deblur_output/table.qza \
                                  --o-composition-table deblur_output/table_pseudocount.qza
```

Then ANCOM can be run with the command below. The sample groupings we are comparing in this tutorial is treatment. 

```bash
qiime composition ancom --i-table deblur_output/table_pseudocount.qza \
                        --m-metadata-file metadata.tsv \
                        --m-metadata-column treatment \ 
                        --output-dir ancom_output
```

## 6. The OTU Approach (Operational Taxonomic Unit)

So far, this workflow has taken the ASV approach. 

Run the OTU approach by inserting the following command after Step 2.3. Follow through and finish the rest of the workflow (from Steps 2.4 to 5.4) with the output table and representative sequences from this command. 

Remember to edit the input files and output files or directories to be able to differentiate between the files generated from the ASV approach and the OTU approach. Do not copy and paste! 

```bash

mkdir otu_output

#de novo otu clustering at 97%
qiime vsearch cluster-features-de-novo \
--i-table deblur_output/table.qza \
--i-sequences deblur_output/representative_sequences.qza \
--p-perc-identity 0.97 \
--p-threads 4 \
--o-clustered-table otu_output/table-dn-97.qza \
--o-clustered-sequences otu_output/rep-seqs-dn-97.qza
```

## 7. Exporting the sequence file, OTU table, taxonomy classifications and tree

This tutorial uses the qiime2 plug ins for downstream analysis. However, we would usually export the files made from qiime2 and import it into R to perform more in depth downtream analysis. The following commands are for your future reference. 

### 7.1 Export commands

```bash
#make directory to store all exported files
mkdir exported_files 

#export rep seqs
qiime tools export deblur_output/representative_sequences.qza --output-dir exported_files

#export table to BIOM file
qiime tools export deblur_output/table.qza --output-dir exported_files

#convert from biom format to txt format
biom convert --to-tsv -i exported_files/feature-table.biom -o exported_files/otu_table.txt

#export tree to tree.nwk file
qiime tools export tree_out/rep_seqs_aligned_masked_tree_rooted.qza --output-dir exported_files

#export taxonomy.qza file to tsv file
qiime tools export taxonomy.qza --output-dir exported_files/
```