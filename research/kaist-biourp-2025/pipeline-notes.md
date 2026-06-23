# Transcriptome analysis

## Summary
- Organism: Mouse N2A cell
- Method: GO analysis with pseudoalignment

## Methods
## 0. Environment preparation

## 1. Data Preparation
SRA sample을 순차적으로 fasta 파일로 변환
```Bash
$ for sample in SRR15090453 SRR15090452 SRR15090443 SRR15090439 SRR15090438 SRR15090437; do
$ fastq-dump --split-3 ${sample};
$ done
```

FASTA file과 GTF file 설치
- Check for the most recent version and name. Using the most recent version is particularly important for gtf file.
```bash
# FASTA file from ensembl.org
$ wget https://ftp.ensembl.org/pub/release-114/fasta/mus_musculus/dna/Mus_musculus.GRCm39.dna.toplevel.fa.gz

# GTF file from ensembl.org
$ wget https://ftp.ensembl.org/pub/release-114/gtf/mus_musculus/Mus_musculus.GRCm39.104.gtf.gz

##Download cdna fasta from ensembl ftp.
$ wget https://ftp.ensembl.org/pub/release-114/fasta/mus_musculus/cdna/Mus_musculus.GRCm39.cdna.all.fa.gz

$ mkdir data/refseq/kallisto/ Mus_musculus/GRCm39.114.cdna/

$ kallisto index -i /mnt/c/WINDOWS/system32/data/refseq/kallisto/Mus_musculus/GRCm39.114.cdna/transcripts.idx /mnt/c/WINDOWS/system32/data/refseq/fasta/Mus_musculus/Mus_musculus.GRCm39.cdna.all.fa.gz

##Make index.log for kallisto index by changing name.
#rename nohup.out index.log *.out
``` 
---
### 결과
|Run|GEO Accession|Name|Name|
|:--|:--|:--|:--|
|SRR15090453|GSM5454279|siControl_1|siCtl_1|
|SRR15090452||siControl_2|siCtl_2|
|SRR15090443|GSM5454280|siControl_3|siCtl_3|
|SRR15090439|GSM5454281|siUpf1_1|siUpf1_1|
|SRR15090438|GSM5454282|siUpf1_2|siUpf1_2|
|SRR15090437|GSM5454283|siUpf1_3|siUpf1_3|
---
## 2. Data Pre-processing
### 2.1. QC(Quality Control)
FastQC 실행
- Per base sequence quality: all pass
- Adapter content: all pass

```Bash
#FastQC-0.11.5
$ mkdir -p ../qc/fastqc
$ fastqc *.fastq -t 12 -o ../qc/fastqc
```

### 2.2. Quantification
```bash
$ mkdir -p log;
for sample in siControl siUpf1; do
  for i in $(seq 1 3); do
    fq1="../raw/"${sample}"_"${i}"_1.fastq"
    fq2="../raw/"${sample}"_"${i}"_2.fastq"
    kallisto quant -i /data/refseq/kallisto/Mus_musculus/GRCm39.114.cdna/transcripts.idx -o ${sample}_${i} -b 100 -t 12 ${fq1} ${fq2} 2>log/${sample}_${i}.quant.log
  done
done
```
```bash
for sample in siControl siUpf1; do
  for i in $(seq 1 3); do
    fq="/mnt/c/WINDOWS/system32/"${sample}"_"${i}".fastq"
    kallisto quant -i /mnt/c/WINDOWS/system32/data/refseq/kallisto/Mus_musculus/GRCm39.114.cdna/transcripts.idx -o ${sample}_${i} --single -l 220 -s 30 -b 100 -t 12  ${fq}>/${sample}_${i}.quant.log
  done
done
```
### 2.3. Annotation & Aggregation
```bash
$ mkdir result;
```
```R
##Read abundance into data.frame
options(stringsAsFactors=FALSE);
fns <- list.files(".", pattern="abundance.tsv", recursive=T);
counts.df <- NULL; tmp.df <- NULL;
for (fn in fns) {
df <- read.table(fn, check.names=F, sep='\t', header=T);
df <- subset(df, select=-c(length, eff_length)); #Drop unwanted columns
if (is.null(counts.df)) {
counts.df <- df[c("target_id", "est_counts")];
tpm.df <- df[c("target_id", "tpm")];
} else {
counts.df <- merge(counts.df, df[c("target_id", "est_counts")], by="target_id", all.x=T, sort=F);
tpm.df <- merge(tpm.df, df[c("target_id", "tpm")], by="target_id", all.x=T, sort=F);
}
}
colnames(counts.df)[-1] <- colnames(tpm.df)[-1] <- dirname(fns);
write.table(counts.df, "data/result/count.isoforms.txt", sep="\t", row.names=F, quote=F);
write.table(tpm.df, "data/result/tpm.isoforms.txt", sep="\t", row.names=F, quote=F);
 
##Read a fasta file
library(seqinr);
fa <- read.fasta(file = "data/refseq/fasta/Mus_musculus/Mus_musculus.GRCm39.cdna.all.fa.gz", seqtype = "DNA", as.string = TRUE, forceDNAtolower = FALSE);
isoformName <- sub("^>(.*?)[[:space:]]cdna.*", "\\1", getAnnot(fa));
geneName <- sub(".*gene:(ENSMUSG.*)[[:space:]]gene_biotype.*", "\\1", getAnnot(fa));
info <- data.frame(isoformName = isoformName, geneName = geneName);
trg <- info[match(counts.df$target_id, info$isoformName), "geneName"];
countsre.aggr <- aggregate(subset(counts.df, select = -target_id), list(target_id = trg), sum);
tpm.aggr <- aggregate(subset(tpm.df, select = -target_id), list(target_id = trg), sum);
write.table(countsre.aggr, "data/result/count.genes.txt", sep="\t", row.names=F, quote=F);
write.table(tpm.aggr, "data/result/tpm.genes.txt", sep="\t", row.names=F, quote=F);
```


## 3. Data analysis
### 3.1. Exploratory
```R
##Load RNA-seq data
###NOISeq-2.34.0
options(stringsAsFactors=FALSE);
library(NOISeq);
library(limma);
##datos <- read.delim("data/result/tpm.genes.txt", row.names=1);
datos <- read.delim("data/result/count.genes.k1.txt", row.names=1);
```
```R
##Prefiltering
keep <- apply(datos, 1, function(x) sum(x >= 1) >= 3);
datos <- datos[keep,];
datos10 <- log(datos+1, 10);
```
```R
##Draw a plot
library(RColorBrewer);
setcol <- c("light green", "dark green");
names(setcol) <- c('siControl', 'siUpf1');
setpch <- c(16,17);
names(setpch) <- c('siControl','siUpf1');
col <- unname(setcol[sub(".*\\.(siControl|siUpf1)_.*$", "\\1", colnames(datos10))]);
mark <- unname(setpch[sub(".*\\.(siControl|siUpf1)_.*$", "\\1", colnames(datos10))]);
lab <- sub(".*\\.(siControl|siUpf1)_.*$", "\\1", colnames(datos10));
condis <- unique(lab); lab <- factor(lab, level=condis);
##pdf("data/figure/MDS.tpm.genes.log10.pdf", wid=4.5, hei=5);
pdf("data/figure/MDS.batch_corrected.genes.log10.pdf", wid=4.5, hei=5);
data2plot <- plotMDS(datos10, pch=mark, col=col);
legend("topleft", legend = condis, pch = mark, col = unname(setcol[condis]), bty = "n");
dev.off();
```
```R
##Function to get PCA results
PCA.dat <- function (input, norm = FALSE, logtransf = FALSE) {
    datos <- input; myfactors <- colnames(input);
    if (!norm) datos <- rpkm(datos);if (!logtransf) datos <- log2(datos + 1);
    resultat <- PCA.GENES(t(datos));
    resultat <- list(result = resultat, factors = myfactors, norm = norm, logtransf = logtransf);
    resultat;
}
```
```R
##Function to plot PCA results
PCA.plot <- function (dat, samples = c(1, 2), plottype = "scores") {
    if (is.null(samples)) samples = 1:2
    if (plottype == "scores") {
        data2plot <- dat$result;
myfactor <- as.character(dat$factors);
        condis <- unique(myfactor);
        setpch <- c(16,17);
names(setpch) <- c('siControl','siUpf1');
        pch <- unname(setpch[sub(".*\\.(siControl|siUpf1)_(.?)$", "\\1", myfactor)]);
        library(RColorBrewer);
        setcol <- c("light green", "dark green");
        names(setcol) <- c("siControl", "siUpf1");
        col <- unname(setcol[sub(".*\\.(siControl|siUpf1)_(.?)$", "\\1", myfactor)]);
        rango <- diff(range(data2plot$scores[, samples]));
        plot(data2plot$scores[, samples], col = "white", xlab = paste("PC", samples[1], round(data2plot$var.exp[samples[1], 1] * 100, 0), "%"), ylab = paste("PC", samples[2], round(data2plot$var.exp[samples[2], 1] * 100, 0), "%"), main = "Scores", xlim = range(data2plot$scores[, samples]) + 0.02 * rango * c(-1, 1), ylim = range(data2plot$scores[, samples]) + 0.02 * rango * c(-1, 1));
        points(data2plot$scores[, samples[1]], data2plot$scores[, samples[2]], pch = pch, col = col, cex = 1.3);
        legend("topleft", condis, pch = pch, col = col, bty = "n");
    }
}
```
 PCA
```R 
#dir.create("figure");
res <- PCA.dat(datos10, norm = TRUE, logtransf = TRUE);
##pdf("data/figure/PCA.tpm.genes.log10.cl.pdf", wid=4.5, hei=5);
pdf("data/figure/PCA.batch_corrected.genes.log10.cl.pdf", wid=4.5, hei=5);
PCA.plot(res);
dev.off();
```
### 3.2. Batch Correction
```R
##remove batch effect
options(stringsAsFactors = FALSE);
cnt <- read.delim("data/result/count.genes.txt", row.names = 1);
smpl <- colnames(cnt);
 
##Prefiltering
keep <- apply(cnt, 1, function(x) sum(x >= 1) >= 3); #75%, or  3 out of 4
fltr <- cnt[keep,];
fltr <- data.frame(row.names=rownames(fltr), sapply(fltr, as.integer));

##Make a SeqExpressionSet
###RUVSeq-1.22.0, EDASeq-2.22.0
library(RUVSeq);
cond <- factor(sub("(.*)_(.?)$", "\\1", colnames(fltr)));
cond <- relevel(cond, ref = "data.raw.siControl");
set <- newSeqExpressionSet(as.matrix(fltr), phenoData = data.frame(cond, row.names=colnames(fltr)));
 
##Upper-quartile (UQ) normalization
set <- betweenLaneNormalization(set, which="upper");
 
##RUVg using control genes
###a set of "in-silico empirical" negative controls
design <- model.matrix(~cond, data=pData(set));
y <- DGEList(counts=counts(set));
y$sample$cond <- cond;
y <- calcNormFactors(y, method="upperquartile");
y <- estimateGLMCommonDisp(y, design);
y <- estimateGLMTagwiseDisp(y, design);
fit <- glmFit(y, design);
lrt <- glmLRT(fit, coef=2); #without (Intercept)
top <- topTags(lrt, n=nrow(set))$table;
min(which(top$PValue > 0.1)); #10,666
empirical <- rownames(set)[which(!(rownames(set) %in% rownames(top)[1:10666]))]; #p > 0.1
set <- RUVg(set, empirical, k=1);
#pData(set2);
#plotPCA(set2, cex=1.2);
cnt_norm <- normCounts(set);
cnt_norm <- transform(cnt_norm, target_id = rownames(cnt_norm));
cnt_norm <- subset(cnt_norm, select = c("target_id", smpl));
colnames(cnt_norm) <- sub("\\.", "_", colnames(cnt_norm));
write.table(cnt_norm, "data/result/count.genes.k1.txt", row.names=F, sep="\t", quote=F);
```

### 3.3. DEG(Differential Expression Gene) analysis
```R
##Load RNA-seq data
options(stringsAsFactors=FALSE);
library(tximport);
files_current <- list.files(".", pattern="^anti.*\\.genes.results$");
files_public <- list.files(".", pattern="^WT.*\\.genes.results$")
files <- c(files_current, files_public)
names(files) <- sub("\\.genes.results", "", files);
txi <- tximport(files, type = "rsem", txIn = FALSE, txOut = FALSE);
 
##Remove genes without count/length
idx <- !apply(txi$length, 1, function(x) all(x == 0)); #FALSE 17509, TRUE 29425
txi$abundance <- txi$abundance[idx,];
txi$counts <- txi$counts[idx,]; txi$length <- txi$length[idx,];
 
##Replace length of 0 with mean length of a gene
idx <- !apply(txi$length, 1, function(x) all(x > 0)); #0
tmp <- txi$length[idx,];
vals <- apply(tmp, 1, function(x) mean(x[x != 0]));
tmp <- sweep(tmp, 1, vals, function(a, b) ifelse(a !=0 , a, b));
txi$length[idx,] <- tmp;
 
##Sample information
condition <- factor(sub("_.?$", "", colnames(txi$counts)));
sampleTable <- data.frame(condition);
rownames(sampleTable) <- colnames(txi$counts);
 
##Using parallelization
library("BiocParallel"); register(MulticoreParam(8));
 
##Make DESeqDataSet objects
###DESeq2-1.28.1
library(DESeq2);
dds <- DESeqDataSetFromTximport(txi, sampleTable, ~condition); #29,394
dds$condition <- relevel(dds$condition, ref = "WT");
dir.create("../../DESeq2/figure", recursive = T);
#saveRDS(dds, file="../../DESeq2/DESeqDataSet.genes.rds");
#dds <- readRDS("../../DESeq2/DESeqDataSet.genes.rds");
 
##Prefiltering
keep <- apply(counts(dds), 1, function(x) sum(x >= 1) >= 3); #50%
dds <- dds[keep,]; #16626
 
##Estimation of dispersion
dds <- DESeq(dds);
 
##Dispersion plot
pdf("../../DESeq2/figure/disp.DESeq2.genes.pdf", wid=5, hei=5);
plotDispEsts(dds, legend=TRUE);
dev.off();
 
#Log fold change shrinkage
res <- lfcShrink(dds, coef="condition_anti_vs_WT", type="apeglm"); 
res <- transform(res, target_id = rownames(res));
res <- subset(res, select = c(target_id, baseMean:padj));
write.table(res, "../../DESeq2/genes.anti_vs_WT.txt", row.names=F, sep="\t", quote=F);
 
#Histogram
pdf("../../DESeq2/figure/anti_vs_WT.pvals.pdf");
hist(res$pvalue, col="gray", xlab="p-value", main="");
dev.off();
```