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

res2.c <- results(deseq2Data.c, pAdjustMethod = "none", alpha = 0.01)
summary(res2.c)
resSig2.c<-res2.c[which(res2.c$padj<0.01),]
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
resSigUvsN.2<-resUvsN.2[which(resUvsN.2$padj<0.01),]
head(resSigUvsN.2[order(resSigUvsN.2$log2FoldChange),])
datatableUvsN.2 <- as.data.frame(resSigUvsN.2)


resOvsN<-results(deseq2Data, contrast=c("Type","obese","normal"), alpha = 0.05)
summary(resOvsN)
resSigOvsN<-resOvsN[which(resOvsN$padj<0.05),]
datatableOvsN <- as.data.frame(resSigOvsN)
head(resSigOvsN[order(resSigOvsN$log2FoldChange),])

resOvsN.2 <- results(deseq2Data, contrast=c("Type","obese","normal"), pAdjustMethod = "none", alpha = 0.01)
summary(resOvsN.2)
resSigOvsN.2<-resOvsN.2[which(resOvsN.2$padj<0.01),]
head(resSigOvsN.2[order(resSigOvsN.2$log2FoldChange),])
datatableOvsN.2 <- as.data.frame(resSigOvsN.2)

resOWvsN<-results(deseq2Data, contrast=c("Type","overweight","normal"), alpha = 0.05)
summary(resOWvsN)
resSigOWvsN<-resOWvsN[which(resOWvsN$padj<0.05),]
datatableOWvsN <- as.data.frame(resSigOWvsN)

resOWvsN.2 <- results(deseq2Data, contrast=c("Type","overweight","normal"), pAdjustMethod = "none", alpha = 0.01)
summary(resOWvsN.2)
resSigOWvsN.2<-resOWvsN.2[which(resOWvsN.2$padj<0.01),]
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

res2OvsN.2 <- results(deseq2Data2, contrast=c("Type","weight","normal"), pAdjustMethod = "none", alpha = 0.01)
summary(res2OvsN.2)
res2SigOvsN.2<-res2OvsN.2[which(res2OvsN.2$padj<0.01),]
head(res2SigOvsN.2[order(res2SigOvsN.2$log2FoldChange),])
datatable2OvsN.2 <- as.data.frame(res2SigOvsN.2)

##volcano plots 
library(tidyverse) 
library(RColorBrewer) 
library(ggrepel) 


negLogPvalue.c <- -log10(resUvsN.2$pvalue)
thres <- -log10(0.01)
Significant.c <- (negLogPvalue.c >= thres)
resUvsN.2 <- cbind(resUvsN.2,negLogPvalue.c,Significant.c)

resUvsN.2$log2FoldChange <- as.numeric(resUvsN.2$log2FoldChange)
resUvsN.2$Significant.c <- as.numeric(resUvsN.2$Significant.c)
resUvsN.2 <- data.frame(resUvsN.2)
resUvsN.2$Expression <- "NO"
resUvsN.2$Expression[resUvsN.2$log2FoldChange > 0 & resUvsN.2$pvalue < 0.01] <- "UP"
resUvsN.2$Expression[resUvsN.2$log2FoldChange < 0 & resUvsN.2$pvalue < 0.01] <- "DOWN"

remove1 <- resUvsN.2 
remove1 <- remove1[-which(rownames(remove1) == "TUBD1"), ]
remove1 <- remove1[-which(rownames(remove1) == "DONSON"), ]

scatter.c <- ggplot(remove1, aes(log2FoldChange, negLogPvalue.c, col = Expression)) +
                    geom_point(size = 2) + labs(color = 'Gene Expression') + xlab(bquote(~log[2]*"Fold Change")) + ylab(bquote(~-log[10]*"P Value")) +
                    theme_set(theme_classic(base_size = 15) +
                                theme(
                                  axis.title.y = element_text(face = "bold", margin = margin(0,20,0,0), size = rel(1.1), color = 'black'),
                                  axis.title.x = element_text(hjust = 0.5, face = "bold", margin = margin(20,0,0,0), size = rel(1.1), color = 'black'),
                                  plot.title = element_text(hjust = 0.5))) + geom_hline(yintercept = -log10(0.01), col = "gray", linetype = 'dashed') + 
                    scale_color_manual(values = c("blue", "grey", "red"), labels = c("Downregulated", "Not significant", "Upregulated")) + scale_x_continuous(breaks = seq(-2, 2, 0.5)) + scale_y_continuous(breaks = seq(0, 7, 1))

##GO Analysis 
##GOseq 
 
genes2.c <- resSig2.c$pvalue < 0.01
names(genes2.c) <- rownames(resSigOvsN)
head(genes2.c)
pwf <- nullp(genes2.c, "hg19", "geneSymbol")
go.results2.c <- goseq(pwf,"hg19", "geneSymbol")
top20pathways.c <-go.results2.c[1:20,]
neglogP.c <- -log10(top20pathways.c$over_represented_pvalue)
top20pathways.c <- cbind(top20pathways.c, neglogP.c)
ggplot(top20pathways.c, aes(x = reorder(term, + neglogP.c), y= neglogP.c)) + geom_bar(stat="identity") +theme_light() + coord_flip() + ylab("-logP")

genes2.c <- datatable2.c$pvalue < 0.01
names(genes2.c) <- rownames(datatable.c)
head(genes2.c)
pwf <- nullp(genes2.c, "hg19", "geneSymbol")
go.results2.c <- goseq(pwf,"hg38", "geneSymbol")
top20pathways.c <-go.results2.c[1:20,]
neglogP.c <- -log10(top20pathways.c$over_represented_pvalue)
top20pathways.c <- cbind(top20pathways.c, neglogP.c)
ggplot(top20pathways.c, aes(x = reorder(term, + neglogP.c), y= neglogP.c)) + geom_bar(stat="identity") +theme_light() + coord_flip() + ylab("-logP")

##continuous
genes2.c <- res2.c$pvalue < 0.01
names(genes2.c) <- rownames(res2.c)
head(genes2.c)
pwf.c <- nullp(genes2.c, "hg19", "geneSymbol")
go.results2.c <- goseq(pwf,"hg38", "geneSymbol")
top10pathways.c <-go.results2.c[1:10,]
neglogP.c <- -log10(top10pathways.c$over_represented_pvalue)
top10pathways.c <- cbind(top10pathways.c, neglogP.c)
ggplot(top10pathways.c, aes(x = reorder(term, + neglogP.c), y= neglogP.c)) + geom_bar(stat="identity") +theme_light(base_size = 22) + coord_flip() + ylab("-logP") + xlab("GO Pathway")

##Underweight
resUvsN.2 <- na.omit(resUvsN.2)
genesUvsN <- resUvsN.2$pvalue < 0.01
names(genesUvsN) <- rownames(resUvsN.2)
head(genesUvsN)
pwf.UvsN <- nullp(genesUvsN, "hg19", "geneSymbol")
go.resultsUvsN <- goseq(pwf.UvsN,"hg38", "geneSymbol")
top10pathwaysUvsN <-go.resultsUvsN[1:10,]
neglogP.UvsN <- -log10(top10pathwaysUvsN$over_represented_pvalue)
top10pathwaysUvsN <- cbind(top10pathwaysUvsN, neglogP.UvsN)
ggplot(top10pathwaysUvsN, aes(x = reorder(term, + neglogP.UvsN), y= neglogP.UvsN)) + geom_bar(stat="identity") +theme_light(base_size = 22) + coord_flip() + ylab("-logP") + xlab("GO Pathway")

##Overweight
resOWvsN.2 <- na.omit(resOWvsN.2)
genesOWvsN <- resOWvsN.2$pvalue < 0.01
names(genesOWvsN) <- rownames(resOWvsN.2)
head(genesOWvsN)
pwf.OWvsN <- nullp(genesOWvsN, "hg19", "geneSymbol")
go.resultsOWvsN <- goseq(pwf.OWvsN,"hg38", "geneSymbol")
top10pathwaysOWvsN <-go.resultsOWvsN[1:10,]
neglogP.OWvsN <- -log10(top10pathwaysOWvsN$over_represented_pvalue)
top10pathwaysOWvsN <- cbind(top10pathwaysOWvsN, neglogP.OWvsN)
ggplot(top10pathwaysOWvsN, aes(x = reorder(term, + neglogP.OWvsN), y= neglogP.OWvsN)) + geom_bar(stat="identity") +theme_light(base_size = 22) + coord_flip() + ylab("-logP") + xlab("GO Pathway")

##Obese
resOvsN.2 <- na.omit(resOvsN.2)
genesOvsN <- resOvsN.2$pvalue < 0.01
names(genesOvsN) <- rownames(resOvsN.2)
head(genesOvsN)
pwf.OvsN <- nullp(genesOvsN, "hg19", "geneSymbol")
go.resultsOvsN <- goseq(pwf.OvsN,"hg38", "geneSymbol")
top10pathwaysOvsN <-go.resultsOvsN[1:10,]
neglogP.OvsN <- -log10(top10pathwaysOvsN$over_represented_pvalue)
top10pathwaysOvsN <- cbind(top10pathwaysOvsN, neglogP.OvsN)
ggplot(top10pathwaysOvsN, aes(x = reorder(term, + neglogP.OvsN), y= neglogP.OvsN)) + geom_bar(stat="identity") +theme_light(base_size = 22) + coord_flip() + ylab("-logP") + xlab("GO Pathway")

##significant pathways 
enriched.GO <- go.results2.c$category[p.adjust(go.results2.c$over_represented_pvalue, method="BH")<.1]
FDR <- p.adjust(go.results2.c$over_represented_pvalue, method="BH")
min(go.results2.c$over_represented_pvalue)
print(FDR)
pvalues <- go.results2.c$over_represented_pvalue
 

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
summary(decideTests(fit2, adjust="none",p.value = 0.01))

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
summary(decideTests(fit5, adjust="none",p.value = 0.01))

DE.3 <- topTable(fit5, adjust="none", p.value = 100, n=Inf, coef=1)

##continuous
BMI <- as.numeric(sample$BMI)
design1 <- model.matrix(~0 + BMI + Age + Method + Sex)
colnames(design1)  
fit3<-lmFit(total,design1)      
fit3<-eBayes(fit3)
summary(decideTests(fit3, adjust="BH", p.value = 0.05))
summary(decideTests(fit3, adjust="none", p.value = 0.01))
topTable(fit3, adjust="none", p.value = 0.01)  
DE.c <- topTable(fit3, adjust="none", p.value = 100, n=Inf, coef=1)
DE.c <- cbind(rownames(DE.c),DE.c)


## GO analysis 
library("goseq")
library("tidyverse")
genes2.c <- DE.c$P.Value < 0.01
names(genes2.c) <- rownames(DE.c)
head(genes2.c)
pwf <- nullp(genes2.c, "hg19", "geneSymbol")
go.results2.c <- goseq(pwf,"hg19", "geneSymbol")
top20pathways.c <-go.results2.c[1:59,]
neglogP.c <- -log10(top20pathways.c$over_represented_pvalue)
top20pathways.c <- cbind(top20pathways.c, neglogP.c)
ggplot(top20pathways.c, aes(x = reorder(term, + neglogP.c), y= neglogP.c)) + geom_bar(stat="identity") +theme_light() + coord_flip() + ylab("-logP")


##OWvsN
genesOW <- DE$P.Value < 0.01
names(genesOW) <- rownames(DE)
head(genesOW)
pwf.OW <- nullp(genesOW, "hg19", "geneSymbol")
go.resultsOW <- goseq(pwf.OW,"hg19", "geneSymbol")
top20pathwaysOW <-go.resultsOW[1:60,]

##OvsN
genesO <- DE.2$P.Value < 0.01
names(genesO) <- rownames(DE.2)
head(genesO)
pwf.O <- nullp(genesO, "hg19", "geneSymbol")
go.resultsO <- goseq(pwf.O,"hg19", "geneSymbol")
top20pathwaysO <-go.resultsO[1:57,]

## Kegg analysis 
library(gage)
library(pathview)
library(ensembldb)
library(biomaRt)
library("AnnotationDbi")
library("org.Hs.eg.db")
library(gageData)
data(kegg.sets.hs)
data(sigmet.idx.hs)
kegg.sets.hs = kegg.sets.hs[sigmet.idx.hs]
head(kegg.sets.hs, 3)

##OWvsN 
DE$symbol <- mapIds(org.Hs.eg.db,
                    keys=row.names(DE),
                    column="SYMBOL",
                    keytype="ALIAS",
                    multiVals="first")
DE$entrez <- mapIds(org.Hs.eg.db,
                    keys=row.names(DE),
                    column="ENTREZID",
                    keytype="ALIAS",
                    multiVals="first")



foldchangesDE <- DE$logFC
names(foldchangesDE) = DE$entrez
head(foldchangesDE)

keggresDE <- gage(foldchangesDE, gsets=kegg.sets.hs, same.dir=TRUE)

attributes(keggresUvsN)
head(keggresUvsN$lesser)

uppathwaysDE <- data.frame(id=rownames(keggresDE$greater), keggresDE$greater)
head(pathwaysUvsN)

downpathwaysDE <- data.frame(id=rownames(keggresDE$less), keggresDE$less)

FDR <- p.adjust(downpathwaysDE$p.val, method="BH")

##OvsN 
DE.2$symbol <- mapIds(org.Hs.eg.db,
                      keys=row.names(DE.2),
                      column="SYMBOL",
                      keytype="ALIAS",
                      multiVals="first")
DE.2$entrez <- mapIds(org.Hs.eg.db,
                      keys=row.names(DE.2),
                      column="ENTREZID",
                      keytype="ALIAS",
                      multiVals="first")



foldchangesDE.2 <- DE.2$logFC
names(foldchangesDE.2) = DE.2$entrez
head(foldchangesDE.2)

keggresDE.2 <- gage(foldchangesDE.2, gsets=kegg.sets.hs, same.dir=TRUE)


uppathwaysDE.2 <- data.frame(id=rownames(keggresDE.2$greater), keggresDE.2$greater)
head(pathwaysUvsN)

downpathwaysDE.2 <- data.frame(id=rownames(keggresDE.2$less), keggresDE.2$less)

FDR <- p.adjust(uppathwaysDE.2$p.val, method="BH")

##continuous
DE.3$symbol <- mapIds(org.Hs.eg.db,
                      keys=row.names(DE.3),
                      column="SYMBOL",
                      keytype="ALIAS",
                      multiVals="first")
DE.3$entrez <- mapIds(org.Hs.eg.db,
                      keys=row.names(DE.3),
                      column="ENTREZID",
                      keytype="ALIAS",
                      multiVals="first")



foldchangesDE.3 <- DE.3$logFC
names(foldchangesDE.3) = DE.3$entrez
head(foldchangesDE.3)

keggresDE.3 <- gage(foldchangesDE.3, gsets=kegg.sets.hs, same.dir=TRUE)


uppathwaysDE.3 <- data.frame(id=rownames(keggresDE.3$greater), keggresDE.3$greater)
head(pathwaysUvsN)

downpathwaysDE.3 <- data.frame(id=rownames(keggresDE.3$less), keggresDE.3$less)

FDR <- p.adjust(downpathwaysDE.3$p.val, method="BH")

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








