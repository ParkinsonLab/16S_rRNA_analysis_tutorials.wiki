## Learning Objectives

1. How to manipulate and analyze 16S data (basic flow)
2. Introduction to packages used to analyze 16S data (phyloseq, vegan)

### 16S Sequencing Overview

- 16S ribosomal RNA is an RNA component of 30S subunit of a prokarotic ribosome
- slow rates of evolution, highly conserved
- Nine hypervariable regions make up the unit
- degree of conservation can vary between regions
    - more conserved → higher level taxonomy
    - less conserved → lower level taxonomy
    - semi conserved regions can provide phylum level as accurately as full 16S gene but still identify lower taxonomic levels
- can be used to determine relative composition of sample

### R Studio

- most R scripting and analyses done in this lab are through R Studio (open source version)
- [https://www.rstudio.com/products/rstudio/](https://www.rstudio.com/products/rstudio/)

### Installing and loading Phyloseq (or any R package)

```r
#install phyloseq
install.packages('BiocManager')
library('BiocManager')
BiocManager::install('phyloseq')
#install other packages
install.packages("vegan")
install.packages("ggpubr")

#load 
library("phyloseq")
library("vegan")
library("ggpubr")
```

### Files needed to import 16S data into R and into a phyloseq object

Reference for more info on importing: [https://joey711.github.io/phyloseq/import-data.html](https://joey711.github.io/phyloseq/import-data.html)

1. otu_table
2. sample_data
3. tax_table
4. tree_file

```r
#load data
data(GlobalPatterns)

#type in obj
GlobalPatterns
#access components
otu_table(GlobalPatterns)
sample_data(GlobalPatterns)
tax_table(GlobalPatterns)
phy_tree(GlobalPatterns)

#example code to merge phyloseq components
#phyloseq_object <- merge_phyloseq(component1, component2, component3, component4)
```

### Applying different normalization methods to your 16S rRNA data

1. Relative Abundance
    - counts for each taxon are divided by total counts in the sample
    - Assumes that total cells extracted from each sample is equivalent
2. Rarefaction
    - normalize by subsampling to even sequencing depths
    - This is sort of like putting all of your counts for a sample in a bag and randomly pulling out a set number of counts so that all samples end up having the same total
3. Absolute Counts
    - Before sequencing, spike-in control bacteria is added at a known volume to a decided amount of suspended fecal matter
    - Enables us to calculate total number of cells isolated from each sample

```r
#subset only to SampleType = Feces for tutorial purposes
GP_poo <- subset_samples(GlobalPatterns, SampleType%in%c("Feces")) #subset
GP_poo <- GP_poo %>% filter_taxa(function(x) sum(x) > 0, prune = TRUE) #remove taxa no longer present

#relative abundance
GP_ra <- transform_sample_counts(GP_poo, function(x) x / sum(x) )

#rarefaction
#rngseed -> if integer, sub-sampling is reproducible each time
#replace -> up to user to decide to subsample with replacement or without replacement
GP_rare <- rarefy_even_depth(GP_poo, sample.size = min(sample_sums(GP_poo)), rngseed = 1234, replace = TRUE, trimOTUs = TRUE)

#absolute normalization won't be shown here but this is a rough guideline
#take relative abundance of OTU table
#using relative abundance of spk-in bacteria, calculate the total 16S copies per gram for each sample with given formula in the spk-in bacteria manual
#multiply relative abundances in each sample by corresponding averaged total 16S copies per gram
```

### Plotting taxonomic bar graphs to show relative composition of the representative microbiome

```r
#Using GP_ra

#agglomerate to taxonomic levels: Family
GP_ra_family <- tax_glom(GP_ra, taxrank = "Family")

#plot only the most abundant 15 families
top10f <- names(sort(taxa_sums(GP_ra_family), TRUE)[1:10])
GP_ra_family_topten <- prune_taxa(top10f, GP_ra_family)

#taxonomic bar chart
p_tax <- plot_bar(GP_ra_family_topten, fill = "Family")
p_tax
```

### Alpha Diversity

```r
#Using Global Patterns

#plot adiv
p_adiv <- plot_richness(GlobalPatterns, x="SampleType", measures=c("Observed", "Shannon"), color = "SampleType") 
p_adiv
p_adiv + geom_boxplot()

#is the adiv significiantly different between SampleType?
#generate adiv measures to calculate stats
adiv_measures <- estimate_richness(GlobalPatterns, split=TRUE) 
adiv_measures
View(adiv_measures)

#calculate stats for Observed measures
kruskal.test(adiv_measures$Observed, sample_data(GlobalPatterns)$SampleType)
```

### Beta Diversity

```r
#Using Global Patterns

#calculate ordination to plot bdiv
ordination_object <- ordinate(GlobalPatterns, method = "PCoA", distance = "bray") 

#plot bdiv
p_bdiv <- plot_ordination(GlobalPatterns, ordination_object, color = "SampleType") 
p_bdiv 

#does SampleType have significant microbial community structure?
#make distance object to calculate stats
do <- phyloseq::distance(GlobalPatterns, "bray")
#permanova, distance test
adonis(do ~ sample_data(GlobalPatterns)$SampleType) 
#permdisp, dispersion test
disp <- betadisper(do, sample_data(GlobalPatterns)$SampleType)
permutest(disp)
```

## For next time…

16S rRNA analysis does not stop here! There are many other ways to analyze and view 16S rRNA data 

→ UpSet Plots

→ DESeq2

→ DGCA