##RNA Datasets Pre-processing - Building Index Files in terminal output
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("Rsubread")
library("Rsubread")
buildindex(basename = "/home/rtangri/scratch/hg38.reference", reference = "/hom\
e/rtangri/scratch/hg38.fa.gz",gappedIndex=TRUE,indexSplit=TRUE,memory=8000)

if(!require(devtools)) install.packages("devtools")
devtools::install_github("kassambara/fastqcr", force = TRUE)

##Quality Control with FastQC

library("fastqcr")
fastqc_install()

setwd("/Users/riyatangri/Downloads/Trimmed")
fastqc(fq.dir = "/Users/riyatangri/Downloads/Data",
       qc.dir = "/Users/riyatangri/Downloads/Data", 
       threads = 1                    
)

setwd("/Users/riyatangri/Downloads/Data")
qc <- qc_aggregate("/Users/riyatangri/Downloads/Data")

qc <- qc_read("/Users/riyatangri/Downloads/Data/SRR7451557_pass_fastqc.zip")
qc_plot(qc, "Per base sequence quality")
qc_plot(qc, "Basic Statistics")
qc_plot(qc, "Per sequence quality scores")
qc_plot(qc, "Per base sequence content")
qc_plot(qc, "Per base N content")
qc_plot(qc, "Per sequence GC content")
qc_plot(qc, "Per base GC content")
qc_plot(qc, "Sequence Length Distribution")
qc_plot(qc, "Sequence Duplication Levels")
overrepresented <- qc_plot(qc, "Overrepresented sequences")
qc_plot(qc, "Adapter Content")
qc_plot(qc, "Kmer Content")

##Trimming Adapters in terminal output

$ cd data#7
$ wget https://github.com/FelixKrueger/TrimGalore/archive/0.6.0.zip
$ unzip 0.6.0.zip
$ rm 0.6.0.zip
$ curl -fsSL https://github.com/FelixKrueger/TrimGalore/archive/0.6.10.tar.gz -o trim_galore.tar.gz
$ tar xvzf trim_galore.tar.gz
$ wget https://repo.anaconda.com/miniconda/Miniconda3-latest-MacOSX-x86_64.sh
$ bash ~/miniconda.sh -b -p Miniconda3-latest-MacOSX-x86_64.sh
$ conda list
$ conda config --add channels defaults
$ conda config --add channels bioconda
$ conda config --add channels conda-forge
$ conda config --set channel_priority strict
$ conda create -n cutadaptenv cutadapt
$ conda activate cutadaptenv
$ ~/scratch/data#7/TrimGalore-0.6.10/trim_galore --(cutadaptenv) [rtangri@gra-login1 scratch]$ phred33 /home/rtangri/scratch/data#7/SRR7451557_pass.fastq.gz
$ ~/scratch/data#7/TrimGalore-0.6.10/trim_galore --phred33 /home/rtangri/scratch/data#7/SRR7451558_pass.fastq.gz
$ ~/scratch/data#7/TrimGalore-0.6.10/trim_galore --phred33 /home/rtangri/scratch/data#7/SRR7451559_pass.fastq.gz
$ ~/scratch/data#7/TrimGalore-0.6.10/trim_galore --phred33 /home/rtangri/scratch/data#7/SRR7451560_pass.fastq.gz
$ ~/scratch/data#7/TrimGalore-0.6.10/trim_galore --phred33 /home/rtangri/scratch/data#7/SRR7451561_pass.fastq.gz
$ ~/scratch/data#7/TrimGalore-0.6.10/trim_galore --phred33 /home/rtangri/scratch/data#7/SRR7451562_pass.fastq.gz
$ ~/scratch/data#7/TrimGalore-0.6.10/trim_galore --phred33 /home/rtangri/scratch/data#7/SRR7451563_pass.fastq.gz
$ ~/scratch/data#7/TrimGalore-0.6.10/trim_galore --phred33 /home/rtangri/scratch/data#7/SRR7451564_pass.fastq.gz
$ ~/scratch/data#7/TrimGalore-0.6.10/trim_galore --phred33 /home/rtangri/scratch/data#7/SRR7451565_pass.fastq.gz
$ ~/scratch/data#7/TrimGalore-0.6.10/trim_galore --phred33 /home/rtangri/scratch/data#7/SRR7451566_pass.fastq.gz
$ ~/scratch/data#7/TrimGalore-0.6.10/trim_galore --phred33 /home/rtangri/scratch/data#7/SRR7451567_pass.fastq.gz
$ ~/scratch/data#7/TrimGalore-0.6.10/trim_galore --phred33 /home/rtangri/scratch/data#7/SRR7451568_pass.fastq.gz
$ ~/scratch/data#7/TrimGalore-0.6.10/trim_galore --phred33 /home/rtangri/scratch/data#7/SRR7451569_pass.fastq.gz

##Alignment 
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("Rsubread")
library("Rsubread")
align(index="./indexfiles.7/hg38.reference", readfile1="./SRR7451561_pass_trimmed.fq.gz", output_file="./Rsubread_alignment.BAM", phredOffset=64)


##merge RNA Datasets 
data7 <- read.table("/Users/riyatangri/Downloads/countskeep7.txt")
data2 <- read.table("/Users/riyatangri/Downloads/countskeep2.txt")
data9 <- read.table("/Users/riyatangri/Downloads/countskeep9.txt")

keep <- intersect(rownames(data9),rownames(data2))

data_frame_merge <- merge(data9, data2,
                          by = 'row.names', all = TRUE)
total <- na.omit(data_frame_merge)
rownames(total) <- total[,1]
total <- total[,-(1:1)]

data_frame_merge2 <- merge(total, data7,
                           by = 'row.names', all = TRUE)
counts <- na.omit(data_frame_merge2)
counts <- data.frame(counts)
rownames(counts) <- counts[,1]
counts <- counts[,-(1:1)]

data13 <- read.table("/Users/riyatangri/Downloads/counts13.txt")
new <- read.table("/Users/riyatangri/Downloads/countsnew.txt")

data_frame_merge4 <- merge(counts, data13,
                           by = 'row.names', all = TRUE)
counts1 <- na.omit(data_frame_merge4)
counts <- data.frame(counts1)
rownames(counts) <- counts[,1]
counts <- counts[,-(1:1)]

data_frame_merge4 <- merge(counts, new,
                           by = 'row.names', all = TRUE)
counts1 <- na.omit(data_frame_merge4)
counts <- data.frame(counts1)
rownames(counts) <- counts[,1]
counts <- counts[,-(1:1)]

ac <- counts
ac[, 1]  <- as.integer(ac[, 1])
ac[, 2]  <- as.integer(ac[, 2])
ac[, 3]  <- as.integer(ac[, 3])
ac[, 4]  <- as.integer(ac[, 4])
ac[, 5]  <-as.integer(ac[, 5])
ac[, 6]  <- as.integer(ac[, 6])
ac[, 7]  <- as.integer(ac[, 7])
ac[, 8]  <-as.integer(ac[, 8])
ac[, 9]  <- as.integer(ac[, 9])
ac[, 10]  <- as.integer(ac[, 10])
ac[, 11]  <- as.integer(ac[, 11])
ac[, 12]  <- as.integer(ac[, 12])
ac[, 13]  <- as.integer(ac[, 13])
ac[, 14]  <- as.integer(ac[, 14])
ac[, 15]  <- as.integer(ac[, 15])
ac[, 16]  <- as.integer(ac[, 16])
ac[, 17]  <- as.integer(ac[, 17])
ac[, 18]  <-as.integer(ac[, 18])
ac[, 19]  <- as.integer(ac[, 19])
ac[, 20]  <- as.integer(ac[, 20])
ac[, 21]  <- as.integer(ac[, 21])
ac[, 22]  <- as.integer(ac[, 22])
ac[, 23]  <- as.integer(ac[, 23])
ac[, 24]  <- as.integer(ac[, 24])
ac[, 25]  <- as.integer(ac[, 25])
ac[, 26]  <- as.integer(ac[, 26])
ac[, 27]  <- as.integer(ac[, 27])
ac[, 28]  <- as.integer(ac[, 28])
ac[, 29]  <- as.integer(ac[, 29])
ac[, 30]  <- as.integer(ac[, 30])
ac[, 31]  <- as.integer(ac[, 31])
ac[, 32]  <- as.integer(ac[, 32])
ac[, 33]  <- as.integer(ac[, 33])
ac[, 34]  <- as.integer(ac[, 34])
ac[, 35]  <- as.integer(ac[, 35])
ac[, 36]  <- as.integer(ac[, 36])
ac[, 37]  <- as.integer(ac[, 37])
ac[, 38]  <- as.integer(ac[, 38])
ac[, 39]  <- as.integer(ac[, 39])
ac[, 40]  <- as.integer(ac[, 40])
ac[, 41]  <- as.integer(ac[, 41])
ac[, 42]  <- as.integer(ac[, 42])
ac[, 43]  <- as.integer(ac[, 43])
ac[, 44]  <- as.integer(ac[, 44])
ac[, 45]  <- as.integer(ac[, 45])
ac[, 46]  <- as.integer(ac[, 46])
ac[, 47]  <- as.integer(ac[, 47])
ac[, 48]  <- as.integer(ac[, 48])
ac[, 49]  <-as.integer(ac[, 49])
ac[, 50]  <- as.integer(ac[, 50])
ac[, 51]  <- as.integer(ac[, 51])
ac[, 52]  <- as.integer(ac[, 52])
ac[, 53]  <- as.integer(ac[, 53])
ac[, 54]  <- as.integer(ac[, 54])
ac[, 55]  <- as.integer(ac[, 55])
ac[, 56]  <- as.integer(ac[, 56])
ac[, 57]  <- as.integer(ac[, 57])
ac[, 58]  <- as.integer(ac[, 58])
ac[, 59]  <- as.integer(ac[, 59])
ac[, 60]  <- as.integer(ac[, 60])
ac[, 61]  <- as.integer(ac[, 61])
ac[, 62]  <- as.integer(ac[, 62])
ac[, 63]  <-as.integer(ac[, 63])
ac[, 64]  <- as.integer(ac[, 64])
ac[, 65]  <- as.integer(ac[, 65])
ac[, 66]  <- as.integer(ac[, 66])
ac[, 67]  <- as.integer(ac[, 67])
ac[, 68]  <- as.integer(ac[, 68])
ac[, 69]  <- as.integer(ac[, 69])
ac[, 70]  <- as.integer(ac[, 70])
ac[, 71]  <- as.integer(ac[, 71])
ac[, 72]  <- as.integer(ac[, 72])
ac[, 73]  <- as.integer(ac[, 73])
ac[, 74]  <- as.integer(ac[, 74])
ac[, 75]  <- as.integer(ac[, 75])
ac[, 76]  <- as.integer(ac[, 76])
ac[, 77]  <- as.integer(ac[, 77])
ac[, 78]  <- as.integer(ac[, 78])
ac[, 79]  <- as.integer(ac[, 79])
ac[, 80]  <- as.integer(ac[, 80])
ac[, 81]  <- as.integer(ac[, 81])
ac[, 82]  <- as.integer(ac[, 82])
ac[, 83]  <- as.integer(ac[, 83])
ac[, 84]  <-as.integer(ac[, 84])
ac[, 85]  <- as.integer(ac[, 85])
ac[, 86]  <- as.integer(ac[, 86])
ac[, 87]  <- as.integer(ac[, 87])
ac[, 88]  <- as.integer(ac[, 88])
ac[, 89]  <- as.integer(ac[, 89])
ac[, 90]  <- as.integer(ac[, 90])
ac[, 91]  <- as.integer(ac[, 91])
ac[, 92]  <- as.integer(ac[, 92])
ac[, 93]  <- as.integer(ac[, 93])
ac[, 94]  <- as.integer(ac[, 94])
ac[, 95]  <- as.integer(ac[, 95])
ac[, 96]  <- as.integer(ac[, 96])
ac[, 97]  <- as.integer(ac[, 97])
ac[, 98]  <- as.integer(ac[, 98])
ac[, 99]  <- as.integer(ac[, 99])
ac[, 100]  <- as.integer(ac[, 100])
ac[, 101]  <- as.integer(ac[, 101])
ac[, 102]  <-as.integer(ac[, 102])
ac[, 103]  <- as.integer(ac[, 103])
ac[, 104]  <- as.integer(ac[, 104])
ac[, 105]  <- as.integer(ac[, 105])
ac[, 106]  <- as.integer(ac[, 106])
ac[, 107]  <- as.integer(ac[, 107])
ac[, 108]  <- as.integer(ac[, 108])
ac[, 109]  <-as.integer(ac[, 109])
ac[, 110]  <- as.integer(ac[, 110])
ac[, 111]  <- as.integer(ac[, 111])
ac[, 112]  <- as.integer(ac[, 112])
ac[, 113]  <- as.integer(ac[, 113])
ac[, 114]  <- as.integer(ac[, 114])
ac[, 115]  <- as.integer(ac[, 115])
ac[, 116]  <- as.integer(ac[, 116])
ac[, 117]  <- as.integer(ac[, 117])
ac[, 118]  <- as.integer(ac[, 118])
ac[, 119]  <- as.integer(ac[, 119])
ac[, 120]  <- as.integer(ac[, 120])
ac[, 121]  <- as.integer(ac[, 121])
ac[, 122]  <- as.integer(ac[, 122])
ac[, 123]  <- as.integer(ac[, 123])
ac[, 124]  <- as.integer(ac[, 124])
ac[, 125]  <- as.integer(ac[, 125])
ac[, 126]  <- as.integer(ac[, 126])
ac[, 127]  <- as.integer(ac[, 127])
ac[, 128]  <- as.integer(ac[, 128])
ac[, 129]  <- as.integer(ac[, 129])
ac[, 130]  <- as.integer(ac[, 130])
ac[, 131]  <- as.integer(ac[, 131])
ac[, 132]  <- as.integer(ac[, 132])
ac[, 133]  <- as.integer(ac[, 133])
ac[, 134]  <- as.integer(ac[, 134])
ac[, 135]  <- as.integer(ac[, 135])
ac[, 136]  <- as.integer(ac[, 136])
ac[, 137]  <- as.integer(ac[, 137])
ac[, 138]  <- as.integer(ac[, 138])
ac[, 139]  <- as.integer(ac[, 139])
ac[, 140]  <- as.integer(ac[, 140])
ac[, 141]  <- as.integer(ac[, 141])
ac[, 142]  <- as.integer(ac[, 142])
ac[, 143]  <- as.integer(ac[, 143])
ac[, 144]  <- as.integer(ac[, 144])
ac[, 145]  <- as.integer(ac[, 145])
ac[, 146]  <- as.integer(ac[, 146])
ac[, 147]  <- as.integer(ac[, 147])

countsdata <- ac

##load in phenotypic data 
sample.c <- read.csv("/Users/riyatangri/Downloads/combingc.csv")
rownames(sample.c) <- sample.c[,1]
sample.c <- sample.c[,-(1:1)]

sampleData <- read.csv("/Users/riyatangri/Downloads/combining.csv")
rownames(sampleData) <- sampleData[,1]
sampleData <- sampleData[,-(1:1)]

##batch effect
library("sva")

##check before batch 
dgeObj <- DGEList(countsdata)

sampleData$Batch <- as.factor(sampleData$Batch)
col.cell <- c("purple", "orange", "green", "red")[sampleData$Batch]
data.frame(sampleData$Type, col.cell)
plotMDS(dgeObj, col=col.cell)

logcounts <- log2(countsdata + 1)
boxplot(logcounts, xlab="", ylab="Counts", las=2, col=statusCol)

##batch effect
batch <- sampleData$Batch
group <- sampleData$Type
adjusted_counts <- ComBat_seq(
  as.matrix(countsdata),
  batch = batch,
  group = group)

##check after batch 
dgeObj <- DGEList(adjusted_counts)

sampleData$Batch <- as.factor(sampleData$Batch)
col.cell <- c("purple", "orange", "green", "red")[sampleData$Batch]
data.frame(sampleData$Type, col.cell)
plotMDS(dgeObj, col=col.cell)

logcounts <- log2(adjusted_counts + 1)
boxplot(logcounts, xlab="", ylab="Counts", las=2, col=statusCol)

# load the library
library(DESeq2)

##continuous
## Making design formula 
deseq2Data.c <- DESeqDataSetFromMatrix(countData=adjusted_counts, 
                                       colData=sample.c, 
                                       design= ~ Age + Method + Sex + BMI)


##Run analysis
deseq2Data.c <- DESeq(deseq2Data.c)
res.c <- results(deseq2Data.c, alpha = 0.05)
summary(res.c)
resSig.c<-res.c[which(res.c$padj<0.05),]
datatable.c <- as.data.frame(resSig.c)
head(resSig.c[order(resSig.c$log2FoldChange),])

res2.c <- results(deseq2Data.c, pAdjustMethod = "none", alpha = 0.005)
summary(res2.c)
resSig2.c<-res2.c[which(res2.c$padj<0.005),]
datatable2.c <- as.data.frame(resSig2.c)
head(resSig2.c[order(resSig2.c$log2FoldChange),])


##categorical
## Making design formula 
deseq2Data <- DESeqDataSetFromMatrix(countData=adjusted_counts, 
                                     colData=sampleData, 
                                     design= ~ Age + Method + Sex + Type)

##Reference level
deseq2Data$Type<-relevel(deseq2Data$Type,"normal")

##Run analysis
deseq2Data <- DESeq(deseq2Data)
resUvsN <- results(deseq2Data, alpha = 0.05)
summary(resUvsN)
resSigUvsN<-resUvsN[which(resUvsN$padj<0.05),]
head(resSigUvsN[order(resSigUvsN$log2FoldChange),])
datatableUvsN <- as.data.frame(resSigUvsN)

resUvsN.2 <- results(deseq2Data, pAdjustMethod = "BH", alpha = 0.05)
summary(resUvsN.2)
resSigUvsN.2<-resUvsN.2[which(resUvsN.2$padj<0.005),]
head(resSigUvsN.2[order(resSigUvsN.2$log2FoldChange),])
datatableUvsN.2 <- as.data.frame(resSigUvsN.2)


resOvsN<-results(deseq2Data, contrast=c("Type","obese","normal"), alpha = 0.05)
summary(resOvsN)
resSigOvsN<-resOvsN[which(resOvsN$padj<0.05),]
datatableOvsN <- as.data.frame(resSigOvsN)
head(resSigOvsN[order(resSigOvsN$log2FoldChange),])

resOvsN.2 <- results(deseq2Data, contrast=c("Type","obese","normal"), pAdjustMethod = "none", alpha = 0.005)
summary(resOvsN.2)
resSigOvsN.2<-resOvsN.2[which(resOvsN.2$padj<0.005),]
head(resSigOvsN.2[order(resSigOvsN.2$log2FoldChange),])
datatableOvsN.2 <- as.data.frame(resSigOvsN.2)

resOWvsN<-results(deseq2Data, contrast=c("Type","overweight","normal"), alpha = 0.05)
summary(resOWvsN)
resSigOWvsN<-resOWvsN[which(resOWvsN$padj<0.05),]
datatableOWvsN <- as.data.frame(resSigOWvsN)

resOWvsN.2 <- results(deseq2Data, contrast=c("Type","overweight","normal"), pAdjustMethod = "none", alpha = 0.005)
summary(resOWvsN.2)
resSigOWvsN.2<-resOWvsN.2[which(resOWvsN.2$padj<0.005),]
head(resSigOWvsN.2[order(resSigOWvsN.2$log2FoldChange),])
datatableOWvsN.2 <- as.data.frame(resSigOWvsN.2)

##combining OW + obese
sampleData2 <- read.csv("/Users/riyatangri/Downloads/combining2.csv")
rownames(sampleData2) <- sampleData2[,1]
sampleData2 <- sampleData2[,-(1:1)]

deseq2Data2 <- DESeqDataSetFromMatrix(countData=adjusted_counts, 
                                      colData=sampleData2, 
                                      design= ~ Age + Method + Sex + Type)

deseq2Data2$Type<-relevel(deseq2Data2$Type,"normal")

deseq2Data2 <- DESeq(deseq2Data2)

res2OvsN<-results(deseq2Data2, contrast=c("Type","weight","normal"), alpha = 0.05)
summary(res2OvsN)
resSigOvsN<-resOvsN[which(resOvsN$padj<0.05),]
datatableOvsN <- as.data.frame(resSigOvsN)
head(resSigOvsN[order(resSigOvsN$log2FoldChange),])

res2OvsN.2 <- results(deseq2Data2, contrast=c("Type","weight","normal"), pAdjustMethod = "none", alpha = 0.005)
summary(res2OvsN.2)
res2SigOvsN.2<-res2OvsN.2[which(res2OvsN.2$padj<0.005),]
head(res2SigOvsN.2[order(res2SigOvsN.2$log2FoldChange),])
datatable2OvsN.2 <- as.data.frame(res2SigOvsN.2)

##volcano plots 
library(tidyverse) 
library(RColorBrewer) 
library(ggrepel) 


negLogPvalue.c <- -log10(resUvsN.2$pvalue)
thres <- -log10(0.005)
Significant.c <- (negLogPvalue.c >= thres)
resUvsN.2 <- cbind(resUvsN.2,negLogPvalue.c,Significant.c)

resUvsN.2$log2FoldChange <- as.numeric(resUvsN.2$log2FoldChange)
resUvsN.2$Significant.c <- as.numeric(resUvsN.2$Significant.c)
resUvsN.2 <- data.frame(resUvsN.2)
resUvsN.2$Expression <- "NO"
resUvsN.2$Expression[resUvsN.2$log2FoldChange > 0 & resUvsN.2$pvalue < 0.005] <- "UP"
resUvsN.2$Expression[resUvsN.2$log2FoldChange < 0 & resUvsN.2$pvalue < 0.005] <- "DOWN"


##GO Analysis 
##GOseq 

genes2.c <- resSig2.c$pvalue < 0.005
names(genes2.c) <- rownames(resSigOvsN)
head(genes2.c)
pwf <- nullp(genes2.c, "hg19", "geneSymbol")
go.results2.c <- goseq(pwf,"hg19", "geneSymbol")

genes2.c <- datatable2.c$pvalue < 0.005
names(genes2.c) <- rownames(datatable.c)
head(genes2.c)
pwf <- nullp(genes2.c, "hg19", "geneSymbol")
go.results2.c <- goseq(pwf,"hg38", "geneSymbol")

##continuous
genes2.c <- res2.c$pvalue < 0.005
names(genes2.c) <- rownames(res2.c)
head(genes2.c)
pwf.c <- nullp(genes2.c, "hg19", "geneSymbol")
go.results2.c <- goseq(pwf,"hg38", "geneSymbol")

##Underweight
resUvsN.2 <- na.omit(resUvsN.2)
genesUvsN <- resUvsN.2$pvalue < 0.005
names(genesUvsN) <- rownames(resUvsN.2)
head(genesUvsN)
pwf.UvsN <- nullp(genesUvsN, "hg19", "geneSymbol")
go.resultsUvsN <- goseq(pwf.UvsN,"hg38", "geneSymbol")

##Overweight
resOWvsN.2 <- na.omit(resOWvsN.2)
genesOWvsN <- resOWvsN.2$pvalue < 0.005
names(genesOWvsN) <- rownames(resOWvsN.2)
head(genesOWvsN)
pwf.OWvsN <- nullp(genesOWvsN, "hg19", "geneSymbol")
go.resultsOWvsN <- goseq(pwf.OWvsN,"hg38", "geneSymbol")

##Obese
resOvsN.2 <- na.omit(resOvsN.2)
genesOvsN <- resOvsN.2$pvalue < 0.005
names(genesOvsN) <- rownames(resOvsN.2)
head(genesOvsN)
pwf.OvsN <- nullp(genesOvsN, "hg19", "geneSymbol")
go.resultsOvsN <- goseq(pwf.OvsN,"hg38", "geneSymbol")


##KEGG Analysis
##pathway 
library("AnnotationDbi")
library("org.Hs.eg.db")
columns(org.Hs.eg.db)
BiocManager::install("biomaRt")
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("ensembldb")
library(ensembldb)
library(biomaRt)

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("pathview")
library(pathview)

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("gage")
library(gage)

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("gageData")
library(gageData)
data(kegg.sets.hs)
data(sigmet.idx.hs)
kegg.sets.hs = kegg.sets.hs[sigmet.idx.hs]
head(kegg.sets.hs, 3)

##UvsN unadjusted
resUvsN.2$symbol <- mapIds(org.Hs.eg.db,
                           keys=row.names(resUvsN.2),
                           column="SYMBOL",
                           keytype="ALIAS",
                           multiVals="first")
resUvsN.2$entrez <- mapIds(org.Hs.eg.db,
                           keys=row.names(resUvsN.2),
                           column="ENTREZID",
                           keytype="ALIAS",
                           multiVals="first")



foldchangesUvsN.2 <- resUvsN.2$log2FoldChange
names(foldchangesUvsN.2) = resUvsN.2$entrez

keggresUvsN.2 <- gage(foldchangesUvsN.2, gsets=kegg.sets.hs, same.dir=TRUE)

uppathwaysUvsN.2 <- data.frame(id=rownames(keggresUvsN.2$greater), keggresUvsN.2$greater)

downpathwaysUvsN.2 <- data.frame(id=rownames(keggresUvsN.2$less), keggresUvsN.2$less)

FDR <- p.adjust(downpathwaysUvsN.2$p.val, method="BH")



##UvsN adjusted
resUvsNpractice <- resUvsN
resUvsNpractice$symbol <- mapIds(org.Hs.eg.db,
                                 keys=row.names(resUvsNpractice),
                                 column="SYMBOL",
                                 keytype="ALIAS",
                                 multiVals="first")
resUvsNpractice$entrez <- mapIds(org.Hs.eg.db,
                                 keys=row.names(resUvsNpractice),
                                 column="ENTREZID",
                                 keytype="ALIAS",
                                 multiVals="first")

foldchangesUvsN <- resUvsNpractice$log2FoldChange
names(foldchangesUvsN) = resUvsNpractice$entrez

keggresUvsN <- gage(foldchangesUvsN, gsets=kegg.sets.hs, same.dir=TRUE)

uppathwaysUvsN <- data.frame(id=rownames(keggresUvsN$greater), keggresUvsN$greater)

downpathwaysUvsN <- data.frame(id=rownames(keggresUvsN$less), keggresUvsN$less)

FDR <- p.adjust(downpathwaysUvsN$p.val, method="BH")


##OvsN 

resOvsN.2$symbol <- mapIds(org.Hs.eg.db,
                           keys=row.names(resOvsN.2),
                           column="SYMBOL",
                           keytype="ALIAS",
                           multiVals="first")
resOvsN.2$entrez <- mapIds(org.Hs.eg.db,
                           keys=row.names(resOvsN.2),
                           column="ENTREZID",
                           keytype="ALIAS",
                           multiVals="first")


foldchangesOvsN.2 <- resOvsN.2$log2FoldChange
names(foldchangesOvsN.2) = resOvsN.2$entrez

keggresOvsN.2 <- gage(foldchangesOvsN.2, gsets=kegg.sets.hs, same.dir=TRUE)

uppathwaysOvsN.2 <- data.frame(id=rownames(keggresOvsN.2$greater), keggresOvsN.2$greater)

downpathwaysOvsN.2 <- data.frame(id=rownames(keggresOvsN.2$less), keggresOvsN.2$less)

FDR <- p.adjust(downpathwaysOvsN.2$p.val, method="BH")

##OWvsN 

resOWvsN.2$symbol <- mapIds(org.Hs.eg.db,
                            keys=row.names(resOWvsN.2),
                            column="SYMBOL",
                            keytype="ALIAS",
                            multiVals="first")
resOWvsN.2$entrez <- mapIds(org.Hs.eg.db,
                            keys=row.names(resOWvsN.2),
                            column="ENTREZID",
                            keytype="ALIAS",
                            multiVals="first")


foldchangesOWvsN.2 <- resOWvsN.2$log2FoldChange
names(foldchangesOWvsN.2) = resOWvsN.2$entrez

keggresOWvsN.2 <- gage(foldchangesOWvsN.2, gsets=kegg.sets.hs, same.dir=TRUE)

uppathwaysOWvsN.2 <- data.frame(id=rownames(keggresOWvsN.2$greater), keggresOWvsN.2$greater)

downpathwaysOWvsN.2 <- data.frame(id=rownames(keggresOWvsN.2$less), keggresOWvsN.2$less)

FDR <- p.adjust(uppathwaysOWvsN.2$p.val, method="BH")

##continuous
res2.c$symbol <- mapIds(org.Hs.eg.db,
                        keys=row.names(res2.c),
                        column="SYMBOL",
                        keytype="ALIAS",
                        multiVals="first")
res2.c$entrez <- mapIds(org.Hs.eg.db,
                        keys=row.names(res2.c),
                        column="ENTREZID",
                        keytype="ALIAS",
                        multiVals="first")


foldchanges2.c <- res2.c$log2FoldChange
names(foldchanges2.c) = res2.c$entrez

keggres2.c <- gage(foldchanges2.c, gsets=kegg.sets.hs, same.dir=TRUE)

uppathways2.c <- data.frame(id=rownames(keggres2.c$greater), keggres2.c$greater)

downpathways2.c <- data.frame(id=rownames(keggres2.c$less), keggres2.c$less)

##Microarray Analysis
##load data 
data <- read.delim("/Users/riyatangri/Downloads/newmicroarray.txt")
rownames(data) <- data[,1]
data <- data[,-(1:1)]
probes <- read.csv("/Users/riyatangri/Downloads/Probe.csv")
rownames(probes) <- probes[,1]
data_frame_merge <- merge(probes, data,
                          by = 'row.names', all = TRUE)
total <- na.omit(data_frame_merge)
total[total==""]<-NA
total<-total[complete.cases(total),]
total <- total[!duplicated(total$Gene),]
rownames(total) <- total[,3]
total <- total[,-(1:3)]

##sample data 
sample <- read.csv("/Users/riyatangri/Downloads/samplenewmicroarray.csv")
row.names(sample) <- sample[,(1:1)]
sample <- sample[,-(1:1)]

##differential analysis 
library(limma)
Type <- sample$Type
Age <- as.numeric(sample$Age)
Method <- sample$Method
Sex <- sample$Sex
design <- model.matrix(~0 + Type + Age + Method + Sex)
colnames(design)                         
fit<-lmFit(total,design)                         
contrast.matrix<-makeContrasts(TypeOverweight-TypeNormal, TypeObese-TypeNormal, levels=design)
fit2<-contrasts.fit(fit,contrast.matrix)                         
fit2<-eBayes(fit2)   

topTable(fit2,coef=1)     
topTable(fit2,coef=1,adjust="BH")                         
results<-decideTests(fit2)
summary(decideTests(fit2, adjust="BH",p.value = 0.05))

topTable(fit2,coef=1)     
topTable(fit2,coef=1,adjust="none")                         
results<-decideTests(fit2)
summary(decideTests(fit2, adjust="none",p.value = 0.005))

##OWvsN
DE <- topTable(fit2, adjust="none", p.value = 100, n=Inf, coef=1)

##OvsN
DE.2 <- topTable(fit2, adjust="none", p.value = 100, n=Inf, coef=2)

##combining OW + Obese
sample.ma.2 <- sample <- read.csv("/Users/riyatangri/Downloads/sample.ma.2.csv")
row.names(sample.ma.2) <- sample.ma.2[,(1:1)]
sample.ma.2 <- sample.ma.2[,-(1:1)]

Type2 <- sample.ma.2$Type
Age2 <- as.numeric(sample.ma.2$Age)
Method2 <- sample.ma.2$Method
Sex2 <- sample.ma.2$Sex
design2 <- model.matrix(~0 + Type2 + Age2 + Method2 + Sex2)
colnames(design2)                         
fit5<-lmFit(total,design2)                         
contrast.matrix2<-makeContrasts(Type2Weight-Type2Normal, levels=design2)
fit5<-contrasts.fit(fit5,contrast.matrix2)                         
fit5<-eBayes(fit5)   

topTable(fit2,coef=1)     
topTable(fit5,coef=1,adjust="BH")                         
results<-decideTests(fit5)
summary(decideTests(fit5, adjust="BH",p.value = 0.05))

topTable(fit5,coef=1)     
topTable(fit5,coef=1,adjust="none")                         
results<-decideTests(fit5)
summary(decideTests(fit5, adjust="none",p.value = 0.005))

DE.3 <- topTable(fit5, adjust="none", p.value = 100, n=Inf, coef=1)

##continuous
BMI <- as.numeric(sample$BMI)
design1 <- model.matrix(~0 + BMI + Age + Method + Sex)
colnames(design1)  
fit3<-lmFit(total,design1)      
fit3<-eBayes(fit3)
summary(decideTests(fit3, adjust="BH", p.value = 0.05))
summary(decideTests(fit3, adjust="none", p.value = 0.005))
topTable(fit3, adjust="none", p.value = 0.01)  
DE.c <- topTable(fit3, adjust="none", p.value = 100, n=Inf, coef=1)
DE.c <- cbind(rownames(DE.c),DE.c)


## GO analysis 
library(clusterProfiler)
library(org.Hs.eg.db)

genes <- rownames(resSig2.c)

GO_results <- enrichGO(
  gene = genes,
  OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "BP",
  pAdjustMethod = "none",
  pvalueCutoff = 0.005,
)

GO_all <- as.data.frame(GO_results)

# KEGG analysis 
library(clusterProfiler)
library(org.Hs.eg.db)

# Select nominally significant genes
DE_sig <- DE[which(DE$P.Value < 0.005), ]

# Convert gene symbols to Entrez IDs
gene_mapping <- bitr(
  rownames(DE_sig),
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# KEGG over-representation analysis
KEGG_results <- enrichKEGG(
  gene = unique(gene_mapping$ENTREZID),
  organism = "hsa",
  keyType = "ncbi-geneid",
  pAdjustMethod = "BH",
  pvalueCutoff = 1,
  qvalueCutoff = 1
)

# Complete results
KEGG_all <- as.data.frame(KEGG_results)

# Nominally enriched pathways
KEGG_nominal <- subset(KEGG_all, pvalue < 0.005)

##PPI Analysis
library(STRINGdb)
library(igraph)
library(tidyverse)
library(RCy3)

string_db <- STRINGdb$new(version="11.5", species=9606, score_threshold=400, input_directory="")

input_genes <- read.csv("genes.csv")
gene_list <- input_genes$Gene_Symbol

mapped_genes <- string_db$map(data.frame(gene=gene_list), "gene", removeUnmappedRows = TRUE)

interactions <- string_db$get_interactions(mapped_genes$STRING_id)

filtered_interactions <- interactions %>% filter(combined_score >= 400)

ppi_network <- graph_from_data_frame(filtered_interactions, directed=FALSE)

plot(ppi_network, vertex.size=5, vertex.label=NA, edge.color="grey")

write.graph(ppi_network, file="ppi_network.graphml", format="graphml")

degree_centrality <- degree(ppi_network)
betweenness_centrality <- betweenness(ppi_network)

sort(degree_centrality, decreasing = TRUE)[1:5]

sort(betweenness_centrality, decreasing = TRUE)[1:5]

cytoscapePing()
createNetworkFromIgraph(ppi_network, "PPI Network")


##Heatmaps
make_status_matrix <- function(results, groups) {
  
  # Identify all nominally significant genes
  genes <- unique(unlist(lapply(
    results[groups], function(x) {
      x$Gene[which(x$PValue < threshold)]
    }
  ), use.names = FALSE))
  
  if (length(genes) == 0) {
    stop("No nominally significant genes.")
  }
  
  # Create association matrix
  mat <- matrix(
    NA_real_,
    nrow = length(genes),
    ncol = length(groups),
    dimnames = list(genes, groups)
  )
  
  for (group in groups) {
    
    df <- results[[group]]
    
    idx <- match(genes, df$Gene)
    
    p <- df$PValue[idx]
    fc <- df$log2FC[idx]
    
    # Not nominally significant
    mat[!is.na(p) & p >= threshold, group] <- 0
    
    # Significant positive associations
    mat[!is.na(p) & p < threshold &
          !is.na(fc) & fc > 0, group] <- 1
    
    # Significant negative associations
    mat[!is.na(p) & p < threshold &
          !is.na(fc) & fc < 0, group] <- -1
  }
  
  if (anyNA(mat)) {
    stop("Resolve missing or unclassifiable estimates.")
  }
  
  return(mat)
}


# Function to generate heatmaps

plot_status_heatmap <- function(mat, filename) {
  
  pheatmap(
    mat,
    color = c("#377EB8", "#D9D9D9", "#D73027"),
    breaks = c(-1.5, -0.5, 0.5, 1.5),
    
    scale = "none",
    
    cluster_rows = nrow(mat) > 1,
    cluster_cols = FALSE,
    
    clustering_distance_rows = "euclidean",
    clustering_method = "complete",
    
    border_color = "white",
    
    legend_breaks = c(-1, 0, 1),
    
    legend_labels = c(
      "Negative (p<0.005)",
      "Not significant",
      "Positive (p<0.005)"
    ),
    
    fontsize = 10,
    fontsize_row = 5,
    fontsize_col = 10,
    
    angle_col = "270",
    
    cellwidth = 38,
    cellheight = 13.31,
    
    main = "Maternal BMI: significant association patterns",
    
    filename = filename,
    width = 7.5,
    height = (13.31 * nrow(mat) + 85) / 72
  )
}


# FIGURE 1A: RNA-seq heatmap

RNA_mat <- make_status_matrix(
  RNAseq$full,
  rna_groups
)

plot_status_heatmap(
  RNA_mat,
  "RNAseq_heatmap_all_genes.pdf"
)


# FIGURE 1B: Microarray heatmap

MA_mat <- make_status_matrix(
  Microarray$full,
  ma_groups
)

plot_status_heatmap(
  MA_mat,
  "Microarray_heatmap_all_genes.pdf"
)


# Verify number of genes and significant associations

nrow(RNA_mat)
colSums(RNA_mat != 0)

nrow(MA_mat)
colSums(MA_mat != 0)


############################################################
# FIGURE 2: UPSET PLOTS
############################################################

library(UpSetR)

# Nominal significance threshold
threshold <- 0.005

############################################################
# FIGURE 2A: RNA-seq
############################################################

# Identify nominally significant genes
RNAseq_genes <- list(
  
  Underweight = unique(
    RNAseq$full$Underweight$Gene[
      which(RNAseq$full$Underweight$PValue < threshold)
    ]
  ),
  
  Overweight = unique(
    RNAseq$full$Overweight$Gene[
      which(RNAseq$full$Overweight$PValue < threshold)
    ]
  ),
  
  Obese = unique(
    RNAseq$full$Obese$Gene[
      which(RNAseq$full$Obese$PValue < threshold)
    ]
  ),
  
  Continuous = unique(
    RNAseq$full$Continuous$Gene[
      which(RNAseq$full$Continuous$PValue < threshold)
    ]
  )
)

# Generate RNA-seq UpSet plot
pdf("Figure2A_RNAseq_UpSet.pdf", width = 8, height = 5)

upset(
  fromList(RNAseq_genes),
  
  sets = c("Underweight", "Overweight",
           "Obese", "Continuous"),
  
  nsets = 4,
  nintersects = NA,
  
  keep.order = TRUE,
  order.by = "freq",
  decreasing = TRUE,
  
  mainbar.y.label = "Number of genes",
  sets.x.label = "Genes per BMI analysis",
  
  main.bar.color = "#3B3B3B",
  sets.bar.color = "#3B3B3B",
  matrix.color = "#3B3B3B",
  
  shade.color = "grey90",
  shade.alpha = 0.5,
  
  point.size = 2,
  line.size = 0.6,
  
  mb.ratio = c(0.75, 0.25),
  
  show.numbers = "yes",
  text.scale = 1
)

dev.off()


############################################################
# FIGURE 2B: MICROARRAY
############################################################

# Identify nominally significant genes
Microarray_genes <- list(
  
  Overweight = unique(
    Microarray$full$Overweight$Gene[
      which(Microarray$full$Overweight$PValue < threshold)
    ]
  ),
  
  Obese = unique(
    Microarray$full$Obese$Gene[
      which(Microarray$full$Obese$PValue < threshold)
    ]
  ),
  
  Continuous = unique(
    Microarray$full$Continuous$Gene[
      which(Microarray$full$Continuous$PValue < threshold)
    ]
  )
)

# Generate microarray UpSet plot
pdf("Figure2B_Microarray_UpSet.pdf", width = 8, height = 5)

upset(
  fromList(Microarray_genes),
  
  sets = c("Overweight", "Obese", "Continuous"),
  
  nsets = 3,
  nintersects = NA,
  
  keep.order = TRUE,
  order.by = "freq",
  decreasing = TRUE,
  
  mainbar.y.label = "Number of genes",
  sets.x.label = "Genes per BMI analysis",
  
  main.bar.color = "#3B3B3B",
  sets.bar.color = "#3B3B3B",
  matrix.color = "#3B3B3B",
  
  shade.color = "grey90",
  shade.alpha = 0.5,
  
  point.size = 2,
  line.size = 0.6,
  
  mb.ratio = c(0.75, 0.25),
  
  show.numbers = "yes",
  text.scale = 1
)

dev.off()


############################################################
# COMPARISON OF RNA-seq AND MICROARRAY GENES
############################################################

# Combine nominally significant genes across BMI analyses
RNAseq_all <- unique(unlist(RNAseq_genes))

Microarray_all <- unique(unlist(Microarray_genes))

# Identify overlapping genes between platforms
overlapping_genes <- intersect(
  RNAseq_all,
  Microarray_all
)

print(overlapping_genes)

length(overlapping_genes)


############################################################
# VERIFY GENE COUNTS
############################################################

# Number of genes per BMI analysis
sapply(RNAseq_genes, length)

sapply(Microarray_genes, length)

# Total unique genes
length(RNAseq_all)

length(Microarray_all)


##Bubble Plots 
############################################################
# FIGURE 3: GO BIOLOGICAL PROCESS ENRICHMENT BUBBLE PLOTS
############################################################

library(ggplot2)
library(ggrepel)
library(gridExtra)
library(grid)

threshold <- 0.005


############################################################
# CALCULATE GO DIRECTIONALITY Z-SCORES
############################################################

prepare_GO <- function(GO, results) {
  
  # Retain nominally enriched GO terms
  GO <- GO[which(GO$pvalue < threshold), , drop = FALSE]
  
  GO$Up <- integer(nrow(GO))
  GO$Down <- integer(nrow(GO))
  
  for (i in seq_len(nrow(GO))) {
    
    # Identify genes contributing to each GO term
    genes <- unique(strsplit(
      as.character(GO$geneID[i]),
      "/",
      fixed = TRUE
    )[[1]])
    
    # Identify corresponding BMI analysis
    group <- as.character(GO$BMI_analysis[i])
    
    df <- results[[group]]
    
    # Obtain log2 fold changes
    fc <- df$log2FC[match(genes, df$Gene)]
    
    # Verify gene identifiers and counts
    if (length(genes) != GO$Count[i] ||
        any(!is.finite(fc))) {
      
      stop("Gene identifier or GO gene count mismatch.")
    }
    
    # Number of genes with increased expression
    GO$Up[i] <- sum(fc > 0)
    
    # Number of genes with decreased expression
    GO$Down[i] <- sum(fc < 0)
  }
  
  # Calculate GO directionality z-score
  GO$Zscore <-
    (GO$Up - GO$Down) / sqrt(GO$Count)
  
  # Calculate negative log10 of unadjusted p-value
  GO$negLogP <- -log10(
    pmax(GO$pvalue, .Machine$double.xmin)
  )
  
  return(GO)
}


############################################################
# PREPARE GO RESULTS
############################################################

# RNA-seq results

GO_RNAseq <- prepare_GO(
  RNAseq_ORA$GO_all,
  RNAseq$full
)


# Microarray results

GO_Microarray <- prepare_GO(
  Microarray_ORA$GO_all,
  Microarray$full
)


############################################################
# DEFINE BMI COLOURS
############################################################

BMI_colors <- c(
  
  "Continuous" = "#4C78A8",
  
  "Underweight" = "#FF983B",
  
  "Overweight" = "#338A38",
  
  "Obese" = "#AC3C7E"
  
)


############################################################
# SELECT GO TERMS LABELLED IN FIGURE 3A: RNA-seq
############################################################

RNAseq_labels <- c(
  
  "GO:0002407",
  "GO:0010810",
  "GO:0019221",
  "GO:0070207",
  "GO:0070206",
  "GO:0070584",
  "GO:0006883",
  "GO:0019218",
  "GO:0046890",
  "GO:0001570",
  "GO:0048568",
  "GO:0031644",
  "GO:0043951",
  "GO:0030003",
  "GO:0045861",
  "GO:0032069",
  "GO:0032103",
  "GO:0060337"
  
)


############################################################
# SELECT GO TERMS LABELLED IN FIGURE 3B: MICROARRAY
############################################################

Microarray_labels <- c(
  
  "GO:0006405",
  "GO:0006913",
  "GO:0007632",
  "GO:0008542",
  "GO:0032465",
  "GO:0034260",
  "GO:0045933",
  "GO:0045987",
  "GO:0046427",
  "GO:0051168",
  "GO:0051169",
  "GO:0051346",
  "GO:0060155",
  "GO:1901623",
  "GO:1904894"
  
)


############################################################
# BUBBLE PLOT FUNCTION
############################################################

make_bubble_plot <- function(data, selected_terms,
                             panel, size_breaks) {
  
  data$BMI_analysis <- factor(
    
    data$BMI_analysis,
    
    levels = c(
      "Continuous",
      "Underweight",
      "Overweight",
      "Obese"
    )
  )
  
  # Select GO terms to label
  label_data <- data[
    data$ID %in% selected_terms, , drop = FALSE
  ]
  
  ggplot(
    data,
    aes(
      x = Zscore,
      y = negLogP
    )
  ) +
    
    # Vertical reference line at zero
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      colour = "grey60",
      linewidth = 0.4
    ) +
    
    # Bubble size represents number of genes
    # Bubble colour represents BMI analysis
    geom_point(
      aes(
        size = Count,
        fill = BMI_analysis
      ),
      shape = 21,
      colour = "grey35",
      alpha = 0.75,
      stroke = 0.3
    ) +
    
    # Label selected GO identifiers
    geom_text_repel(
      
      data = label_data,
      
      aes(label = ID),
      
      size = 2.8,
      colour = "black",
      max.overlaps = Inf,
      box.padding = 0.2,
      point.padding = 0.1,
      segment.colour = NA,
      seed = 1
    ) +
    
    # BMI colours
    scale_fill_manual(
      values = BMI_colors,
      drop = TRUE
    ) +
    
    # Bubble size scale
    scale_size_continuous(
      range = c(3, 9),
      breaks = size_breaks
    ) +
    
    # Axis and legend labels
    labs(
      
      x = "GO Directionality Z-score",
      
      y = expression(
        -log[10]("unadjusted p-value")
      ),
      
      size = "Genes in GO term",
      
      fill = "BMI analysis",
      
      tag = panel
    ) +
    
    # Legend formatting
    guides(
      
      size = guide_legend(
        order = 1,
        override.aes = list(
          fill = "white",
          alpha = 1
        )
      ),
      
      fill = guide_legend(
        order = 2,
        override.aes = list(
          size = 3,
          alpha = 1
        )
      )
    ) +
    
    theme_bw(base_size = 11) +
    
    theme(
      
      panel.grid.minor = element_blank(),
      
      panel.grid.major = element_line(
        colour = "grey90"
      ),
      
      panel.border = element_rect(
        colour = "grey50",
        linewidth = 0.4
      ),
      
      legend.position = "bottom",
      
      legend.box = "horizontal",
      
      legend.title = element_text(size = 9),
      
      legend.text = element_text(size = 8),
      
      axis.title = element_text(size = 10),
      
      axis.text = element_text(size = 8),
      
      plot.tag = element_text(size = 18)
    )
}


############################################################
# FIGURE 3A: RNA-seq
############################################################

Figure3A <- make_bubble_plot(
  
  data = GO_RNAseq,
  
  selected_terms = RNAseq_labels,
  
  panel = "A",
  
  size_breaks = c(2, 4, 6, 8)
  
) +
  
  scale_x_continuous(
    breaks = c(-1, 0, 1, 2, 3)
  ) +
  
  scale_y_continuous(
    breaks = c(2.5, 3, 3.5, 4)
  )

print(Figure3A)


############################################################
# FIGURE 3B: MICROARRAY
############################################################

Figure3B <- make_bubble_plot(
  
  data = GO_Microarray,
  
  selected_terms = Microarray_labels,
  
  panel = "B",
  
  size_breaks = c(2, 2.5, 3, 3.5, 4)
  
) +
  
  scale_x_continuous(
    breaks = c(0, 0.5, 1, 1.5)
  ) +
  
  scale_y_continuous(
    breaks = c(2.5, 2.75, 3)
  )

print(Figure3B)


############################################################
# CREATE ACCOMPANYING GO TERM TABLES
############################################################

make_GO_table <- function(data, selected_terms) {
  
  # Match selected GO terms to descriptions
  idx <- match(selected_terms, data$ID)
  
  if (anyNA(idx)) {
    warning("Some selected GO terms are missing.")
  }
  
  table_data <- data.frame(
    
    ID = selected_terms[!is.na(idx)],
    
    Description = data$Description[idx[!is.na(idx)]]
    
  )
  
  # Wrap longer pathway descriptions
  table_data$Description <- vapply(
    
    table_data$Description,
    
    function(x) {
      
      paste(strwrap(x, width = 32), collapse = "\n")
      
    },
    
    character(1)
  )
  
  # Create formatted table
  tableGrob(
    
    table_data,
    
    rows = NULL,
    
    theme = ttheme_minimal(
      
      base_size = 9,
      
      core = list(
        
        fg_params = list(
          hjust = 0,
          x = 0.02
        ),
        
        bg_params = list(
          fill = "white",
          col = NA
        ),
        
        padding = unit(c(1.5, 1.5), "mm")
      ),
      
      colhead = list(
        
        fg_params = list(
          fontface = "bold"
        ),
        
        bg_params = list(
          fill = "white",
          col = NA
        )
      )
    )
  )
}


############################################################
# TABLE 3A: RNA-seq
############################################################

Table3A <- make_GO_table(
  
  GO_RNAseq,
  
  RNAseq_labels
  
)


############################################################
# TABLE 3B: MICROARRAY
############################################################

Table3B <- make_GO_table(
  
  GO_Microarray,
  
  Microarray_labels
  
)

