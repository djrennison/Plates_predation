---
  title: "QTL-Final"

# **QTL Analyses for Benthic-Limnetic armor**
  
  ## **Load packages**
library(qtl)
library(qtl2)
library(openxlsx)
library(ggplot2)
library(tidyverse)
library(ggcorrplot)
library(Hmisc)
library(RColorBrewer)
library(car)
library(vioplot)
library(sm)
library(dagitty)
library(ggridges)
#library(rtracklayer)
#library(biomaRt)
library(data.table)
library(kinship2)


## kinship
#ids not in pedigree
#F2_P11_41	NA	NA	NA
#F2_P14_34	F1_P14_15	F1_P14_6	NA
#F2_P14_38	F1_P14_1	F1_P14_27	NA
#F2_P8_2	NA	NA	NA

test1 <- read.csv("finalped3.csv")
pedall <- pedigree(id=test1$id, dadid=test1$dadid, momid=test1$momid, sex=test1$sex)
plot(pedall)
kinall <- kinship(pedall)

##heritability 
#match ids between files
temp <- read.csv("finalped.csv")
head(temp)
phenotype <- read.csv("Pheno_26_f.csv")
phenotype$id <- temp$New.ID[match(phenotype$id, temp$Individual)]
head(phenotype)

phenotype2 <- phenotype[,-1]
rownames(phenotype2) <- phenotype[,1]
head(phenotype2)
#write.csv(phenotype2,"phenotype2.csv")
phenotype <- read.csv("phenotype2.csv")
phenotype2 <- phenotype[,-1]
rownames(phenotype2) <- phenotype[,1]
head(phenotype2)


covar <- read.csv("Covar.csv")
head(covar)
covar$id <- temp$New.ID[match(covar$id, temp$Individual)]
head(covar)
covar2 <- covar[,-1]
rownames(covar2) <- covar[,1]
head(covar2)
#write.csv(covar2,"covariance2.csv")
covar <- read.csv("covariance2.csv")
covar2 <- covar[,-1]
rownames(covar2) <- covar[,1]
head(covar2)


phenotype <- read.csv("Pheno_26_f.csv")
temp3 <- read.csv("Pheno-050426.csv")
head(temp3)
temp3$adj_plate_number <- phenotype$adj_plate_number[match(temp3$id, phenotype$id)]
temp3$adj_plate_area <- phenotype$adj_plate_area[match(temp3$id, phenotype$id)]
temp3$adj_FD <- phenotype$adj_FD[match(temp3$id, phenotype$id)]
temp3$adj_PG <- phenotype$adj_PG[match(temp3$id, phenotype$id)]
temp3$adj_PS <- phenotype$adj_PS[match(temp3$id, phenotype$id)]
temp3$adj_area_old <- phenotype$adj_area_old[match(temp3$id, phenotype$id)]
temp3$adj_plate_number_old <- phenotype$adj_plate_number_old[match(temp3$id, phenotype$id)]
#write.csv(temp3,"Pheno-050426_2.csv")


#overall estimate of heritability 
#estimate heritability of the traits with a linear mixed model. 
#used sex and family as covariates
hsq <- est_herit(phenotype2,kinall,covar2)
#adj_plate_number       adj_plate_area
#0.3454084            0.1910117   


## ** QTL**


#400 individuals 

genotype <- read.cross("csvs", dir="/Users/dianarennison/Desktop/Laura_2025", genfile = "pondsAll.fixedgeno_recode.csv", na.strings = c("-", "NA"), phefile = "Pheno-050426_2.csv", alleles=c("A", "B"), genotypes=c("A", "H", "B"))


genotype <- jittermap(genotype,amount=0.0001)
genotype
summary(genotype)

#Reassign original data file
genotypeBin <- genotype

#Set up formula for PVE (Percent Variance Explained)
getPVE <- function(LOD, N) { 
  100 * (1 - 10 ^ ((-2*LOD)/N))
}
```

### **Plate Number**

399 individuals

#Perform interval mapping for the phenotype of interest and plot output
Speckout <- scanone(genotypeBin, pheno.col = "adj_plate_number", method="hk")
summary(Speckout)
plot(Speckout, alternate.chrid = TRUE)

#Calculate conditional genotype probabilities given observed marker data
genotypeBin.gp <- sim.geno(genotypeBin, step = 1, n.draws=16, error.prob=0.01)

#Calculate genotype probabilities
Basic_GB <- calc.genoprob(genotypeBin.gp, step=1, error.prob=0.01)

#Perform interval mapping on conditional genotypes with permutation to determine significance
Speckout_perm <- scanone(genotypeBin.gp, pheno.col="adj_plate_number", method="hk", n.perm=1000)
summary(Speckout_perm)
plot(Speckout_perm)

#Plot original graph from scaone with with 5% threshold
summary(Speckout, threshold = 3.72)

#chr  pos   lod
#chrVII:14362516    7 48.0 17.97
#chrXI:8917248   11.2 40.0  3.98
#chrXXI:8161980    21 30.4  4.20


#Calculate 1.5-LOD  support interval for each chromosome with LOD over 3.74
lodint(Speckout, chr=7, drop = 1.5)
#chr     pos      lod
#chrVII:18212914   7 46.7699 15.58391
#chrVII:14362516   7 47.9953 17.97184
#scaff47:1323824   7 50.9964 16.23469


lodint(Speckout, chr=11.2, drop = 1.5)
#chr     pos      lod
#chrXI:13687243 11.2 31.2079 2.075707
#chrXI:8917248  11.2 40.0325 3.982039
#chrXI:3727751  11.2 49.6584 2.362612

lodint(Speckout, chr=21, drop = 1.5)
#chr     pos      lod
#scaff37:1771491  21 19.1180 2.687708
#chrXXI:8161980   21 30.3630 4.197090
#chrXXI:10758927  21 38.6335 2.418492

```


### **Control for Covariates **

#396 individuals 
#5% Lod threshold is 3.68

#Calculate conditional genotype probabilities given observed marker data
genotypeBin.gp <- sim.geno(genotypeBin, step = 1, n.draws=16, error.prob=0.01)

#Add Sex and Family as additive covariates to one matrix called "ac"
ac <- pull.pheno(genotypeBin.gp, c("Sex_Num","Family"))

#Recalculate genotype probabilities
Covar_GB <- calc.genoprob(genotypeBin.gp, step=1, error.prob=0.01)

#Run scanone given covariates
plate_number_Bin.hk <- scanone(Covar_GB, pheno.col= "adj_plate_number",use="complete.obs", method="hk",addcovar=ac)

#Plot results of all chromosomes, usning LOD scores 
plot(plate_number_Bin.hk, ylab="LOD score")

#Obtain LOD threshold at 5% 
operm.hk <- scanone(Covar_GB,pheno.col= "adj_plate_number",method="hk",addcovar=ac,n.perm=10000)
summary(operm.hk, alpha=0.05)

#Get maximum LOD score on each chromosome surpassing 5%
summary(plate_number_Bin.hk, threshold=3.63) 
add.threshold(plate_number_Bin.hk, perms = operm.hk, alpha = 0.05)
#Calculate 1.5-LOD  support interval for each chromosome with LOD over 3.74
lodint(plate_number_Bin.hk, chr=7, drop = 1.5)
lodint(plate_number_Bin.hk, chr=21, drop = 1.5)

#chr     pos      lod
#chrVII:18212914   7 46.7699 16.77086
#chrVII:15789078   7 48.6286 18.35981
#scaff47:1323824   7 50.9964 16.63764
#chrVII:10084594 	7  50.7769 16.82602206
100 * (1 - 10 ^ ((-2*18.35981)/395))
#19.26926


#chr     pos      lod
#chrXXI:1887507  21  22.0809 2.4402262
#c21.loc17       21 17.0000 2.245491
#chrXXI:7943091  21 30.5571 3.767388
#c21.loc41       21 41.0000 2.144318
#chrXXI:9789275  21 40.0838. 2.548647239
100 * (1 - 10 ^ ((-2*3.767388)/395))



#Map out effect plots
#Plot results of only Chr 7, usning LOD scores 
plot(plate_number_Bin.hk, ylab="LOD score", chr = 7, col="blue") 
add.threshold(plate_number_Bin.hk, chr = 7, perms = operm.hk, alpha = 0.05)


mar7 <- find.marker(genotypeBin.gp, chr=7, pos=48.6)
number_mar7 <- effectplot(genotypeBin.gp, mname1=mar7, pheno.col = "adj_plate_number", ylab="Plate Number", xlab="Genotype")

sex <- pull.pheno(Covar_GB, "Sex_Num")
geno_prob_sex <- sim.geno(Covar_GB, step = 1, n.draws=16, error.prob=0.01)
effectplot(geno_prob_sex, mname2=mar7, mname1="Sex_Num", pheno.col = "adj_plate_number", ylab="Plate Number", xlab="Genotype")

fam <- pull.pheno(Covar_GB, "Family")
geno_prob_fam <- sim.geno(Covar_GB, step = 1, n.draws=16, error.prob=0.01)
effectplot(geno_prob_fam, mname2=mar7, mname1="Family", pheno.col = "adj_plate_number", ylab="Plate Number", xlab="Genotype")


#Plot results of only Chr 21, usning LOD scores 
plot(plate_number_Bin.hk, ylab="LOD score", chr = 21, col="blue") 
add.threshold(plate_number_Bin.hk, chr = 7, perms = operm.hk, alpha = 0.05)

mar21 <- find.marker(genotypeBin.gp, chr=21, pos=30.6)
number_mar21 <- effectplot(genotypeBin.gp, mname1=mar21, pheno.col = "adj_plate_number", ylab="Plate Number", xlab="Genotype")

fam <- pull.pheno(Covar_GB, "Family")
geno_prob_fam <- sim.geno(Covar_GB, step = 1, n.draws=16, error.prob=0.01)
effectplot(geno_prob_fam, mname2=mar21, mname1="Family", pheno.col = "adj_plate_number", ylab="Plate Number", xlab="Genotype")



####Plate area

### **Control for Covariates **

#327 individuals 
#5% Lod threshold is 3.64

#Calculate conditional genotype probabilities given observed marker data
genotypeBin.gp <- sim.geno(genotypeBin, step = 1, n.draws=16, error.prob=0.01)

#Add Sex and Family as additive covariates to one matrix called "ac"
ac <- pull.pheno(genotypeBin.gp, c("Sex_Num","Family"))

#Recalculate genotype probabilities
Covar_GB <- calc.genoprob(genotypeBin.gp, step=1, error.prob=0.01)

#Run scanone given covariates
plate_area_Bin.hk <- scanone(Covar_GB, pheno.col= "adj_area_old",use="complete.obs", method="hk",addcovar=ac)

#Plot results of all chromosomes, using LOD scores 
plot(plate_area_Bin.hk, ylab="LOD score")

#Obtain LOD threshold at 5% 
operm.hk <- scanone(Covar_GB,pheno.col= "adj_area_old",method="hk",addcovar=ac,n.perm=10000)
summary(operm.hk, alpha=0.05)

#Get maximum LOD score on each chromosome surpassing 5%
summary(plate_area_Bin.hk, threshold=3.67) 
add.threshold(plate_area_Bin.hk, perms = operm.hk, alpha = 0.05)

#chr  pos   lod
#c7.loc47          7 47.0 13.83
#chrXI:13471122 11.2 45.2  6.61
#chrXXI:9470267   21 30.8  3.65

#Calculate 1.5-LOD  support interval for each chromosome with LOD over 3.74
lodint(plate_area_Bin.hk, chr=7, drop = 1.5)
#chr     pos      lod
#c7.loc44          7 44.0000 12.05476
#chrVII:19799478.   7 44.8004 12.610843657
#c7.loc47          7 47.0000 13.83275
#chrVII:15042886    7 47.4250 13.813739506
#chrVII:12570128   7 49.6382 11.90727
#17.84904

lodint(plate_area_Bin.hk, chr=11.2, drop = 1.5)
#chr     pos      lod
#chrXI:11967333 11.2 35.0364 4.835701
#chrXI:13471122 11.2 45.2240 6.614423
#c11.2.loc49    11.2 49.0000 5.108035
#chrXI:4753030. 11.2  47.2983 5.7322483
100 * (1 - 10 ^ ((-2*13.83275)/324))


#Map out effect plots
#Plot results of only Chr 7, using LOD scores 
plot(plate_area_Bin.hk, ylab="LOD score", chr = 7, col="blue") 
add.threshold(plate_area_Bin.hk, chr = 7, perms = operm.hk, alpha = 0.05)


mar7 <- find.marker(genotypeBin.gp, chr=7, pos=47.0)
number_mar7 <- effectplot(genotypeBin.gp, mname1=mar7, pheno.col = "adj_area_old", ylab="Plate Area", xlab="Genotype")

sex <- pull.pheno(Covar_GB, "Sex_Num")
geno_prob_sex <- sim.geno(Covar_GB, step = 1, n.draws=16, error.prob=0.01)
effectplot(geno_prob_sex, mname2=mar7, mname1="Sex_Num", pheno.col = "adj_area_old", ylab="Plate Area", xlab="Genotype")

fam <- pull.pheno(Covar_GB, "Family")
geno_prob_fam <- sim.geno(Covar_GB, step = 1, n.draws=16, error.prob=0.01)
effectplot(geno_prob_fam, mname2=mar7, mname1="Family", pheno.col = "adj_area_old", ylab="Plate Area", xlab="Genotype")


#Plot results of only Chr 11.2, usning LOD scores 
plot(plate_area_Bin.hk, ylab="LOD score", chr = 11.2, col="blue") 
add.threshold(plate_area_Bin.hk, chr = 11.2, perms = operm.hk, alpha = 0.05)

mar11.2 <- find.marker(genotypeBin.gp, chr=11.2, pos=45.2)
number_mar11.2 <- effectplot(genotypeBin.gp, mname1=mar11.2, pheno.col = "adj_area_old", ylab="Plate Area", xlab="Genotype")

fam <- pull.pheno(Covar_GB, "Family")
geno_prob_fam <- sim.geno(Covar_GB, step = 1, n.draws=16, error.prob=0.01)
effectplot(geno_prob_fam, mname2=mar11.2, mname1="Family", pheno.col = "adj_area_old", ylab="Plate Number", xlab="Genotype")



####Pelvic Spines

### **Control for Covariates **

#397 individuals 
#5% Lod threshold is 3.71

#Calculate conditional genotype probabilities given observed marker data
genotypeBin.gp <- sim.geno(genotypeBin, step = 1, n.draws=16, error.prob=0.01)

#Add Sex and Family as additive covariates to one matrix called "ac"
ac <- pull.pheno(genotypeBin.gp, c("Sex_Num","Family"))

#Recalculate genotype probabilities
Covar_GB <- calc.genoprob(genotypeBin.gp, step=1, error.prob=0.01)

#Run scanone given covariates
ps_Bin.hk <- scanone(Covar_GB, pheno.col="adj_PS",use="complete.obs", method="hk",addcovar=ac)

#Plot results of all chromosomes, usning LOD scores 
plot(ps_Bin.hk, ylab="LOD score")

#Obtain LOD threshold at 5% 
operm.hk <- scanone(Covar_GB,pheno.col= "adj_PS",method="hk",addcovar=ac,n.perm=10000)
summary(operm.hk, alpha=0.05)

#Get maximum LOD score on each chromosome surpassing 5%
summary(ps_Bin.hk, threshold=3.71) 
add.threshold(ps_Bin.hk, perms = operm.hk, alpha = 0.05)


#Calculate 1.5-LOD  support interval for each chromosome with LOD over 3.74
lodint(ps_Bin.hk, chr=7, drop = 1.5)
#chr pos      lod
#chrVII:26882936    7   0 57.86346
#chrVII:26882936    7   0 57.86346
#c7.loc4            7   4 56.36131
chrVII:27109929
chrVII:26640810

100 * (1 - 10 ^ ((-2*57.86346)/397))


#Map out effect plots
#Plot results of only Chr 7, using LOD scores 
#plot(ps_Bin.hk, ylab="LOD score", chr = 7, col="blue") 
#add.threshold(ps_Bin.hk, chr = 7, perms = operm.hk, alpha = 0.05)


#mar7 <- find.marker(genotypeBin.gp, chr=7, pos=0)
#number_mar7 <- effectplot(genotypeBin.gp, mname1=mar7, pheno.col = "adj_PS", ylab="Pelvic Spine Length", xlab="Genotype")

#sex <- pull.pheno(Covar_GB, "Sex_Num")
#geno_prob_sex <- sim.geno(Covar_GB, step = 1, n.draws=16, error.prob=0.01)
#effectplot(geno_prob_sex, mname2=mar7, mname1="Sex_Num", pheno.col = "adj_PS", ylab="Pelvic Spine Length", xlab="Genotype")

#fam <- pull.pheno(Covar_GB, "Family")
#geno_prob_fam <- sim.geno(Covar_GB, step = 1, n.draws=16, error.prob=0.01)
#effectplot(geno_prob_fam, mname2=mar7, mname1="Family", pheno.col = "adj_PS", ylab="Pelvic Spine Length", xlab="Genotype")


####First Spines

### **Control for Covariates **

#397 individuals 
#5% Lod threshold is 3.78

#Calculate conditional genotype probabilities given observed marker data
genotypeBin.gp <- sim.geno(genotypeBin, step = 1, n.draws=16, error.prob=0.01)

#Add Sex and Family as additive covariates to one matrix called "ac"
ac <- pull.pheno(genotypeBin.gp, c("Sex_Num","Family"))
#ac <- pull.pheno(genotypeBin.gp, c("Family"))

#Recalculate genotype probabilities
Covar_GB <- calc.genoprob(genotypeBin.gp, step=1, error.prob=0.01)

#Run scanone given covariates
fd_Bin.hk <- scanone(Covar_GB, pheno.col="adj_FD",use="complete.obs", method="hk",addcovar=ac)

#Plot results of all chromosomes, usning LOD scores 
plot(fd_Bin.hk, ylab="LOD score")

#Obtain LOD threshold at 5% 
operm.hk <- scanone(Covar_GB,pheno.col= "adj_FD",method="hk",addcovar=ac,n.perm=10000)
summary(operm.hk, alpha=0.05)

#Get maximum LOD score on each chromosome surpassing 5%
summary(fd_Bin.hk, threshold=3.41) 
add.threshold(fd_Bin.hk, perms = operm.hk, alpha = 0.05)


#Calculate 1.5-LOD  support interval for each chromosome with LOD over 3.74
lodint(fd_Bin.hk, chr=9, drop = 1.5)
#chr pos      lod
#scaff177:126761   9   0 2.730898
#c9.loc13          9  13 3.841954
#chrIX:18651900     9 18.5023 3.64842407
#c9.loc32          9  32 2.163118
#chrIX:6555202.     9 32.7696 1.95167032
100 * (1 - 10 ^ ((-2*3.841954)/397))


100 * (1 - 10 ^ ((-2*3.56)/397))


#Map out effect plots
#Plot results of only Chr 9, using LOD scores 
plot(fd_Bin.hk, ylab="LOD score", chr = 9, col="blue") 
add.threshold(ps_Bin.hk, chr = 9, perms = operm.hk, alpha = 0.05)

mar7 <- find.marker(genotypeBin.gp, chr=9, pos=0)
number_mar7 <- effectplot(genotypeBin.gp, mname1=mar7, pheno.col = "adj_FD", ylab="First Dorsal Spine Length", xlab="Genotype")

sex <- pull.pheno(Covar_GB, "Sex_Num")
geno_prob_sex <- sim.geno(Covar_GB, step = 1, n.draws=16, error.prob=0.01)
effectplot(geno_prob_sex, mname2=mar7, mname1="Sex_Num", pheno.col = "adj_FD", ylab="First Dorsal Spine Length", xlab="Genotype")

fam <- pull.pheno(Covar_GB, "Family")
geno_prob_fam <- sim.geno(Covar_GB, step = 1, n.draws=16, error.prob=0.01)
effectplot(geno_prob_fam, mname2=mar7, mname1="Family", pheno.col = "adj_FD", ylab="First Dorsal Spine Length", xlab="Genotype")


####Second Spines

### **Control for Covariates **

#395 individuals 

#Calculate conditional genotype probabilities given observed marker data
genotypeBin.gp <- sim.geno(genotypeBin, step = 1, n.draws=16, error.prob=0.01)

#Add Sex and Family as additive covariates to one matrix called "ac"
ac <- pull.pheno(genotypeBin.gp, c("Sex_Num","Family"))
#ac <- pull.pheno(genotypeBin.gp, c("Family"))

#Recalculate genotype probabilities
Covar_GB <- calc.genoprob(genotypeBin.gp, step=1, error.prob=0.01)

#Run scanone given covariates
Sd_Bin.hk <- scanone(Covar_GB, pheno.col="adj_SD",use="complete.obs", method="hk",addcovar=ac)


#Plot results of all chromosomes, usning LOD scores 
plot(Sd_Bin.hk, ylab="LOD score")

#Obtain LOD threshold at 5% 
operm.hk <- scanone(Covar_GB,pheno.col= "adj_SD",method="hk",addcovar=ac,n.perm=10000)
summary(operm.hk, alpha=0.05)

#Get maximum LOD score on each chromosome surpassing 5%
summary(Sd_Bin.hk, threshold=3.69) 
add.threshold(Sd_Bin.hk, perms = operm.hk, alpha = 0.05)

######
#By Family
genotypefam1 <- subset(genotype, ind=301:400) # 5 & 11 note short 1 fish
genotypeBin <- genotypefam1 

genotypefam2 <- subset(genotype, ind=1:100) #6 & 7
genotypeBin <- genotypefam2

genotypefam3 <- subset(genotype, ind=101:199) #8 & 10 note short 1 fish
genotypeBin <- genotypefam3

genotypefam4 <- subset(genotype, ind=200:300) #12 & 14 
genotypeBin <- genotypefam4


summary(genotypeBin)


#plate number 
#Calculate conditional genotype probabilities given observed marker data
genotypeBin.gp <- sim.geno(genotypeBin, step = 1, n.draws=16, error.prob=0.01)

#Add Sex and Family as additive covariates to one matrix called "ac"
ac <- pull.pheno(genotypeBin.gp, c("Sex_Num"))

#Recalculate genotype probabilities
Covar_GB <- calc.genoprob(genotypeBin.gp, step=1, error.prob=0.01)

#Run scanone given covariates
plate_number_Bin.hk <- scanone(Covar_GB, pheno.col= "adj_plate_number",use="complete.obs", method="hk",addcovar=ac)

#Plot results of all chromosomes, using LOD scores 
plot(plate_number_Bin.hk, ylab="LOD score")

#Obtain LOD threshold at 5% 
operm.hk <- scanone(Covar_GB,pheno.col= "adj_plate_number",method="hk",addcovar=ac,n.perm=1000)
summary(operm.hk, alpha=0.05)

#Get maximum LOD score on each chromosome surpassing 5%
add.threshold(plate_number_Bin.hk, perms = operm.hk, alpha = 0.05)
summary(plate_number_Bin.hk, threshold=3.63) #Fam_1
summary(plate_number_Bin.hk, threshold=3.79) #Fam_2
#chr pos  lod
#c7.loc49   7  49 6.28
summary(plate_number_Bin.hk, threshold=3.75) #Fam_3
#chrVII:19799478   7 44.8 6.15
summary(plate_number_Bin.hk, threshold=3.49) #Fam_3
#chrVII:14362516   7  48 4.44

#plate area
genotypefam1 <- subset(genotype, ind=301:400) # 5 & 11 note short 1 fish
genotypeBin <- genotypefam1 

genotypefam2 <- subset(genotype, ind=1:100) #6 & 7
genotypeBin <- genotypefam2

genotypefam3 <- subset(genotype, ind=101:199) #8 & 10 note short 1 fish
genotypeBin <- genotypefam3

genotypefam4 <- subset(genotype, ind=200:300) #12 & 14 
genotypeBin <- genotypefam4


#Calculate conditional genotype probabilities given observed marker data
genotypeBin.gp <- sim.geno(genotypeBin, step = 1, n.draws=16, error.prob=0.01)

#Add Sex and Family as additive covariates to one matrix called "ac"
ac <- pull.pheno(genotypeBin.gp, c("Sex_Num"))

#Recalculate genotype probabilities
Covar_GB <- calc.genoprob(genotypeBin.gp, step=1, error.prob=0.01)

#Run scanone given covariates
plate_number_Bin.hk <- scanone(Covar_GB, pheno.col= "adj_area_old",use="complete.obs", method="hk",addcovar=ac)

#Plot results of all chromosomes, using LOD scores 
plot(plate_number_Bin.hk, ylab="LOD score")

#Obtain LOD threshold at 5% 
operm.hk <- scanone(Covar_GB,pheno.col= "adj_area_old",method="hk",addcovar=ac,n.perm=1000)
summary(operm.hk, alpha=0.05)

#Get maximum LOD score on each chromosome surpassing 5%
add.threshold(plate_number_Bin.hk, perms = operm.hk, alpha = 0.05)


summary(plate_number_Bin.hk, threshold=3.72) #Fam_2
#chrVII:16459556   7 46.2 4.44
#chrX:3602377     10 47.3 4.02
summary(plate_number_Bin.hk, threshold=3.88) #Fam_3
#chrVII:19799478   7 44.8 6.01
#c20.loc28        20 28.0 3.91
summary(plate_number_Bin.hk, threshold=3.92) #Fam_4
#chrVII:3516728   7 61.7 5.51

#####

