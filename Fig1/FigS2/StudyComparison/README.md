# Comparing databases of activated sludge 

### Information of public accessible databases

Four recently pubulished databases associated with activated sludge microbiomes were downloaded for comparison. They were selected mainly by following reasons:

1. They encompass plentiful assembled MAGs from full-scale WTTPs readily for comparison
2. The samples span other countries/regions, providing a extension of our study to examine the spatial biodiversity of activated sludge microbiomes in the larger scale 

The references are listed below:

1. Ye, L., Mei, R., Liu, W.-T., Ren, H. & Zhang, X.-X. Machine learning-aided analyses of thousands of draft genomes reveal specific features of activated sludge processes. *Microbiome* **8**, 16 (2020).
2. Singleton, C. M. *et al.* Connecting structure to function with the recovery of over 1000 high-quality metagenome-assembled genomes from activated sludge using long-read sequencing. *Nature Communications* **12**, 2009 (2021).
3. Haryono, M. A. S. *et al.* Recovery of High Quality Metagenome-Assembled Genomes From Full-Scale Activated Sludge Microbial Communities in a Tropical Climate Using Longitudinal Metagenome Sampling. *Front Microbiol* **13**, 869135 (2022).
4. Abdulkadir Nafi’u *et al.* Genome-centric analyses of 165 metagenomes show that mobile genetic elements are crucial for the transmission of antimicrobial resistance genes to pathogens in activated sludge and wastewater. *Microbiology Spectrum* **12**, e02918-23 (2024). 

We abbreviate these databases by calling them Microbiome, NC, Frontiers and MS, respectively. Notably, all the databases originally provide **undereplicated MAGs** which means **not clustered at species level**, according to the relevant documentations. In brief, the Microbiome database has 2,045 MAGs of 114 samples, NC database has 3,733 MAGs of 23 samples, Frontiers database has 9,079 MAGs of 24 samples, and MS databse has 5,916 MAGs of 165 samples. Moreover, the MS database was created with the data from divergent studies. It consisted of wastewater and activated sludge microbiomes with known or unknown sampling metadata. Thus for fair comparison, we retained only part of the MAGs that were source-confident and identially derived from the aerobic zones of full-scale WWTPs by a manual examination of the source studies.

### Filtration of MS database with the confident metadata of activated sludge studies

#### Text mining of SRA metadata

##### Primary search in SRA Run Selector 

Keywords for filtration

```
# webserver 
((((sludge) AND (metagenome) OR ((sludge) AND metagenomic))) NOT amplicon 
# local
Metagenomic and Genomic 
WGS, WGA, WXS, WCS, and OTHER
```

SRA Run list- 13,829 runs  

```
SRR_Acc_List_metaG.txt
```

##### Further refinement to retain data derived from aerobic zones/WWTPs 

Retain runs of potential aerobic source

```
filter_aerobes.py
```

Retain runs of potential WWTP source

```
filter_WTTPs.py
```

Filtered SRA Run lists- 1,170 and 6,301 runs, respectively  

```
SRA_filtered_aerobes_all.txt 
SRA_filtered_WTTPs_all.txt
```

#### Manual examination of the resulting filtered lists

This is first relied on the information of  publications on the NCBI BioProject. If no available information, we utilized the identities of runs, samples and projects as keywords for directly searching. The project abstract and sample submission stated the potential contents and authors of publishment. We also searched the articles according to these pieces of information. As such, the sampling protocols would be generally confirmed if they were published. The curated results could be found in following files.      

```
SraRunTable_metaG_manual_aerobes.xlsx
SraRunTable_metaG_manual_WTTPs.xlsx
# summary
SraRun_metaG_summary_list.xlsx
```

#### Applied curated SRA list to MS database

MAG list for comparison- 293 source-confident MAGs  

```
download_list.txt
```

### Dereplicating original MAGs of each database separately at 95% ANI

Dereplication- This resulted 1,604 dereplicated MAGs for Microbiome database, 1,562 for NC database, 1,060 for Frontiers, and 222 for MS database. 

```
dRep dereplicate <output_path> -g <input_path>/*.fa -p 15 -d -comp 50 -con 10 -nc 0.30 -pa 0.9 -sa 0.95
```

### Comparing dereplicated MAGs among the databases

Dereplication- This resulted 8,008 winners and 1,275 losers showed in Extended Data Fig. S2

```
The same as for separate dereplication.
```

