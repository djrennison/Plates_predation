setwd("/Users/dianarennison/Desktop/Laura_2025")

library(reshape2)
library(plyr)
library(dplyr)
library(ggplot2)
se <- function(x) sqrt(var(x)/length(x)) #standard error equation


###########################
#Analysis
b <- read.csv("Pheno_26_t.csv") #size adjusted phenotypes 
head(b)
b$Pond <- as.factor(b$Pond)


##Estimating Selection

data2 <- b[,-c(4,6,10)] #remove the columns that are unnecessary (old incorrect size corrections)

head(data2)

datalong <- melt(data2, id.vars = c("id", "Pond", "Generation"), na.rm=TRUE) #melt the data
head(datalong)

##subset the data by generation
time_1 <- subset(datalong, datalong$Generation == "F2")
time_4 <- subset(datalong, datalong$Generation == "F3")
head(time_1)
head(time_4)



#######################


temp_time_1 <- time_1 %>%
	group_by(Pond, variable) %>% #groups together by Pond and variable
	summarise(avg=mean(value), sd=sd(value), var=var(value), ste=se(value), nind=length(id)) %>% #summarizes the mean, standard deviation, variation, standard error, etc and adds to the group
	ungroup() %>% #ungroups the Pond and variable
	data.frame() #makes it a data frame
head(temp_time_1)


temp_time_4 <- time_4 %>%
	group_by(Pond, variable) %>%
	summarise(avg=mean(value), sd=sd(value), var=var(value), ste=se(value), nind=length(id)) %>% #summarizes the mean, standard deviation, variation, standard error, etc and adds to the group
	ungroup() %>% #ungroups the Pond and variable
	data.frame() #makes it a data frame
head(temp_time_4)


###############

##compare time points 1 and 4 - to estimate evolution
position <- match(paste(temp_time_4$Pond, temp_time_4$variable), paste(temp_time_1$Pond, temp_time_1$variable), na.omit) #matches the Pond and variables in F2 to F3
temp_time_4$time_1_avg <- temp_time_1$avg[position]
temp_time_4$time_1_sd <- temp_time_1$sd[position]
temp_time_4$time_1_var <- temp_time_1$var[position]

temp_time_4$Pond <- as.factor(temp_time_4$Pond) #makes the Pond a factor
temp_time_4$treatment <- as.character(temp_time_4$Pond) # makes Treatment a character
temp_time_4$treatment[temp_time_4$treatment == 5] <- "control"
temp_time_4$treatment[temp_time_4$treatment == 6] <- "control"
temp_time_4$treatment[temp_time_4$treatment == 7] <- "predation"
temp_time_4$treatment[temp_time_4$treatment == 8] <- "control"
temp_time_4$treatment[temp_time_4$treatment == 10] <- "predation"
temp_time_4$treatment[temp_time_4$treatment == 11] <- "predation"
temp_time_4$treatment[temp_time_4$treatment == 12] <- "predation"
temp_time_4$treatment[temp_time_4$treatment == 14] <- "control"

temp_time_4$change <- (temp_time_4$avg - temp_time_4$time_1_avg) #the selection change
head(temp_time_4)

#estimate the pooled standard deviation for time_1 and time_2 for each pond
temp_time_4$poolstdev <- ((temp_time_4$sd + temp_time_4$time_1_sd/2))

#estimate the standardized change (i.e. the standardized selection estimate)
temp_time_4$sdchange <- ((temp_time_4$change)/(temp_time_4$poolstdev))
head(temp_time_4)

temp_time_4$family <- as.character(temp_time_4$Pond)
temp_time_4$family[temp_time_4$family == "5"] <- "1"
temp_time_4$family[temp_time_4$family == "6"] <- "2"
temp_time_4$family[temp_time_4$family == "7"] <- "2"
temp_time_4$family[temp_time_4$family == "8"] <- "3"
temp_time_4$family[temp_time_4$family == "10"] <- "3"
temp_time_4$family[temp_time_4$family == "11"] <- "1"
temp_time_4$family[temp_time_4$family == "12"] <- "4"
temp_time_4$family[temp_time_4$family == "14"] <- "4"


#subset to just plot spine traits
plate_traits <- temp_time_4[!(temp_time_4$variable %in% c("adj_FD", "adj_PS", "adj_SD")), ]

#Overall pattern of evolution
f <- ggplot(plate_traits, aes(treatment, sdchange))
f +  facet_wrap(~variable, nrow = 1) + geom_boxplot(size=1) + geom_point(aes(col=family, size = 1.5)) + geom_hline(yintercept=0, linetype=2) + ylab("Evolutionary Response (h)") + theme_bw() + theme(axis.line = element_line(color="black"), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank(), panel.background = element_blank())


other_traits <- temp_time_4[(temp_time_4$variable %in% c("adj_FD", "adj_PS", "adj_SD")), ]

f <- ggplot(other_traits, aes(treatment, sdchange))
f +  facet_wrap(~variable, nrow = 1) + geom_boxplot(size=1) + geom_point(aes(col=family, size = 1.5)) + geom_hline(yintercept=0, linetype=2) + ylab("Evolutionary Response (h)") + theme_bw() + theme(axis.line = element_line(color="black"), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank(), panel.background = element_blank())




##test signifcance of the evolutionary response for each trait

y <- subset(temp_time_4, temp_time_4$variable == "adj_area_old")
t.test(y$sdchange, mu=0)
mean(y$sdchange)
se(y$sdchange)
#t = -0.72507, df = 7, p-value = 0.4919
#alternative hypothesis: true mean is not equal to 0
#95 percent confidence interval:
#  -0.2474773  0.1313245
#sample estimates:
#  mean of x 
#-0.05807641 
#se(y$sdchange)
#[1] 0.08009769

y <- subset(temp_time_4, temp_time_4 $variable == "adj_plate_number")
t.test(y$sdchange, mu=0)
se(y$sdchange)
#data:  y$sdchange
#t = -3.3362, df = 7, p-value = 0.01248
#alternative hypothesis: true mean is not equal to 0
#95 percent confidence interval:
#  -0.21739694 -0.03705115
#sample estimates:
#  mean of x 
#-0.127224 

# se(y$sdchange)
#[1] 0.03813413



y <- subset(temp_time_4, temp_time_4 $variable == "buttress")
t.test(y$sdchange, mu=0)
se(y$sdchange)
#data:  y$sdchange
#t = -0.72938, df = 7, p-value = 0.4895
#alternative hypothesis: true mean is not equal to 0
#95 percent confidence interval:
#  -0.2274414  0.1202075
#sample estimates:
#  mean of x 
#-0.05361695 

# se(y$sdchange)
#[1] 0.07351041


final_avg <- temp_time_4

head(final_avg)

##estimate the treatment effect predation - control for each pond
treatment <- final_avg %>%
	group_by(family, variable) %>%
	do(treat=as.numeric((.$sdchange[.$treatment == "predation"]) - (.$sdchange[.$treatment == "control"]))) %>%
	data.frame %>%
	mutate(treat=as.numeric(treat))

##Plot the treatment effect
f <- ggplot(treatment, aes(variable, treat))
f  + geom_boxplot(size=1) + geom_point(aes(col=family, size = 1.5)) + geom_hline(yintercept=0, linetype=2) + ylab("Evolutionary Response (h)") + theme_bw() + theme(axis.line = element_line(color="black"), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank(), panel.background = element_blank())


#subset to just plot trait traits
plate_traits_2 <- treatment[!(treatment$variable %in% c("adj_FD", "adj_PS", "adj_SD")), ]

f <- ggplot(plate_traits_2, aes(variable, treat))
f  + geom_boxplot(size=1) + geom_point(aes(col=family, size = 1.5)) + geom_hline(yintercept=0, linetype=2) + ylab("Evolutionary Response (h)") + theme_bw() + theme(axis.line = element_line(color="black"), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank(), panel.background = element_blank())

other_traits_2 <- treatment[(treatment$variable %in% c("adj_FD", "adj_PS", "adj_SD")), ]
f <- ggplot(other_traits_2, aes(variable, treat))
f  + geom_boxplot(size=1) + geom_point(aes(col=family, size = 1.5)) + geom_hline(yintercept=0, linetype=2) + ylab("Evolutionary Response (h)") + theme_bw() + theme(axis.line = element_line(color="black"), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank(), panel.background = element_blank())



#test the significance of the treatment effect for each trait
y <- subset(treatment, treatment$variable == "adj_area_old")
t.test(y$treat, mu=0)
#data:  y$treat
#t = 6.2111, df = 3, p-value = 0.008411
#alternative hypothesis: true mean is not equal to 0
#95 percent confidence interval:
#  0.1675269 0.5195895
#sample estimates:
#  mean of x 
#0.3435582 

se(y$treat)
#0.0553132

#buttressing
y <- subset(treatment, treatment$variable == "buttress")
t.test(y$treat, mu=0)
#One Sample t-test

#data:  y$treat
#t = 0.37097, df = 3, p-value = 0.7353
#alternative hypothesis: true mean is not equal to 0
#95 percent confidence interval:
#  -0.2927815  0.3700451
#sample estimates:
 # mean of x 
#0.03863182 
se(y$treat)
#[1] 0.1041379

#data:  y$treat
#t = 0.77641, df = 3, p-value = 0.4941
#alternative hypothesis: true mean is not equal to 0
#95 percent confidence interval:
#  -0.2051127  0.3374899
#sample estimates:
#  mean of x 
#0.06618858 
se(y$treat)
#[1] 0.08524929

##Lande Arnold Analysis

#custom function
beta.before.after <- function(means.before, means.after, P.matrix){
  # means.before, means.after are vectors of the same length
  # var.before is a symmetric covariance matrix with dimensions equal to length of mean vectors
  if(!all(c(dim(P.matrix), length(means.after)) == length(means.before)))
    stop("dimensions of vectors and matrix do not agree")
  means.after <- unlist(as.vector(means.after))
  means.before <- unlist(as.vector(means.before))
  results <- list()
  results$s.std <- ((means.after - means.before) / (sqrt(diag(P.matrix))))
  results$s <- ((means.after - means.before))
  results$beta <- solve(P.matrix) %*% results$s
  colnames(results$beta) <- "beta"
  results$beta.std <- results$beta*sqrt(diag(P.matrix))
  return(results)
}


p3 <- data2
head(data2)

F3 <-subset(p3, p3$Generation == "F3") 
F2 <-subset(p3, p3$Generation == "F2") 
head(F2)
dim(F2)
#correlation analysis 
F2_input <- F2[,c(3,4,5,6,7)]
F3_input <- F3[,c(3,4,5,6,7)]
C.F2 <- cor(na.omit(F2_input))
C.F3 <- cor(na.omit(F3_input))
C.matrix <- ((C.F2 + C.F3)/2)

n_ponds <- unique(F2$Pond)

select_temp <- matrix(NA, nrow=length(n_ponds),ncol=21) 
colnames(select_temp) <-c("s.std_number","s.std_fd","s.std_ps","s.std_sd","s.std_area","s_number","sd_fd","s_ps","s_sd","s_area","beta_number","beta_fd","beta_ps","beta_sd","beta_area","beta.std_number","beta.std_fd","beta.std_ps","beta.std_sd","beta.std_area","pond")

dim(select_temp)
head(select_temp)

#i <- 1

for(i in 1:length(n_ponds)) {
  x <- subset(F2, F2$Pond == n_ponds[i])
  F2_input <- x[,c(3,4,5,6,7)] 
  x2 <- subset(F3, F3$Pond == n_ponds[i])
  F3_input <- x2[,c(3,4,5,6,7)]
  means.before <- apply(F2_input, 2, FUN=mean, na.rm=TRUE)
  means.after <- apply(F3_input, 2, FUN=mean, na.rm=TRUE)
  P.F2 <- var(F2_input, na.rm=TRUE)
  P.F3 <- var(F3_input, na.rm=TRUE)
  P.matrix <- ((P.F2 + P.F3)/2)
  select_temp[i,] <- c(unlist(beta.before.after(means.before, means.after, P.matrix)),paste(n_ponds[i])) 
}
head(select_temp)
select_temp <- as.data.frame(select_temp)
#add treatment
select_temp$pond <- as.factor(select_temp$pond)
select_temp$treatment <- as.character(select_temp$pond)
select_temp$treatment[select_temp$treatment == 10] <- "pred"  
select_temp$treatment[select_temp$treatment == 11] <- "pred"  
select_temp$treatment[select_temp$treatment == 12] <- "pred"  
select_temp$treatment[select_temp$treatment == 7] <- "pred"  
select_temp$treatment[select_temp$treatment == 5] <- "control"  
select_temp$treatment[select_temp$treatment == 6] <- "control"  
select_temp$treatment[select_temp$treatment == 8] <- "control"  
select_temp$treatment[select_temp$treatment == 14] <- "control"  


#add family
select_temp$family <- as.character(select_temp $pond)
select_temp$family[select_temp$family == "5"] <- "1" 
select_temp$family[select_temp$family == "6"] <- "2"  
select_temp$family[select_temp$family == "8"] <- "3" 
select_temp$family[select_temp$family == "10"] <- "3" 
select_temp$family[select_temp$family == "11"] <- "1"  
select_temp$family[select_temp$family == "7"] <- "2" 
select_temp$family[select_temp$family == "12"] <- "4"  
select_temp$family[select_temp$family == "14"] <- "4"
head(select_temp)



#Estimating treatment effect
library(plyr)
library(reshape2)
library(dplyr)
library(ggplot2)
library(tidyr)

Lande <- read.csv("lande_output_26_final.csv")
#Lande <- select_temp
Lande_long <- melt(Lande, id.vars = c("pond", "treatment","family" ))
head(Lande_long)
Lande_long <- Lande_long %>% 
  rename(coefficient = variable)
  Lande_long <- Lande_long %>% 
  rename(estimate = value)

Lande_long2 <- separate(Lande_long, coefficient, into = c("coefficient", "trait"), sep = "_")
head(Lande_long2)


data <- Lande_long2
data$estimate <- as.numeric(data$estimate)
data$family <- as.factor(data$family)

head(data)

data_suba <- subset(data,data$coefficient == "s.std")
data_subb <- subset(data,data$coefficient == "beta.std")


#overall pattern of evolution s
f <- ggplot(data_suba, aes(treatment, estimate))
f +  facet_wrap(~trait, nrow = 1) + geom_boxplot(size=1) + geom_point(aes(col=family, size = 1.5)) + geom_hline(yintercept=0, linetype=2) + ylab("Evolutionary Response (s)") + theme_bw() + theme(axis.line = element_line(color="black"), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank(), panel.background = element_blank())


#overall pattern of evolution beta
f <- ggplot(data_subb, aes(trait, estimate), colour = coefficient)
f + geom_boxplot(size=1) + geom_jitter(aes(col=treatment, size=1.5)) + geom_hline(yintercept=0, linetype=2) + theme_bw() + theme(axis.line = element_line(colour = "black"), panel.grid.major = element_blank(),panel.grid.minor = element_blank(), panel.border = element_blank(),panel.background = element_blank()) + xlab("Trait") + ylab("Evolutionary Response") 

plate_traits <- data_subb[!(data_subb$trait %in% c("fd", "ps", "sd")), ]

trait_order <- c("number", "area")

plate_traits$trait <- factor(
  plate_traits$trait,
  levels = trait_order
)


f <- ggplot(plate_traits, aes(treatment, estimate))
f +  facet_wrap(~trait, nrow = 1) + geom_boxplot(size=1) + geom_point(aes(col=family, size = 1.5)) + geom_hline(yintercept=0, linetype=2) + ylab("Evolutionary Response (beta)") + theme_bw() + theme(axis.line = element_line(color="black"), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank(), panel.background = element_blank())


other_traits <- data_subb[(data_subb$trait %in% c("fd", "ps", "sd")), ]


f <- ggplot(other_traits, aes(treatment, estimate))
f +  facet_wrap(~trait, nrow = 1) + geom_boxplot(size=1) + geom_point(aes(col=family, size = 1.5)) + geom_hline(yintercept=0, linetype=2) + ylab("Evolutionary Response (beta)") + theme_bw() + theme(axis.line = element_line(color="black"), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank(), panel.background = element_blank())


beta <- data_subb%>%
  group_by(trait,family)%>%
  do(treat = as.numeric((.$estimate[.$treatment == "pred"]) - (.$estimate[.$treatment == "control"]))) %>%
  data.frame %>%
  mutate(treat = as.numeric(treat))
head(beta)

sel <- data_suba%>%
  group_by(trait,family)%>%
  do(treat = as.numeric((.$estimate[.$treatment == "pred"]) - (.$estimate[.$treatment == "control"]))) %>%
  data.frame %>%
  mutate(treat = as.numeric(treat))
head(sel)

#lets plot our treatment effect on beta

plate_traits <- beta[!(beta$trait %in% c("fd", "ps", "sd")), ]

f <- ggplot(plate_traits, aes(trait, treat))
f + geom_boxplot(size=1) + geom_jitter(aes(col=family, size = 1.5)) + geom_hline(yintercept=0, linetype=2) + theme_bw() + theme(axis.line = element_line(colour = "black"), panel.grid.major = element_blank(),panel.grid.minor = element_blank(), panel.border = element_blank(),panel.background = element_blank()) + xlab("Trait") + ylab("Treatment") 







#significance testing 
xx <- subset(beta, beta$trait == "area")
t.test(xx$treat,mu=0)
mean(xx$treat, na.rm = TRUE)
se(xx$treat)
#data:  xx$treat
#t = 3.5176, df = 3, p-value = 0.03898
#alternative hypothesis: true mean is not equal to 0
#95 percent confidence interval:
#  0.07966885 1.59258644
#sample estimates:
#  mean of x 
#0.8361276 
#se 0.2376973



zz <- subset(beta, beta$trait == "number")
t.test(zz$treat,mu=0)

#data:  zz$treat
#t = -2.2939, df = 3, p-value = 0.1056
#alternative hypothesis: true mean is not equal to 0
#95 percent confidence interval:
 # -1.0987749  0.1782852
#sample estimates:
#  mean of x 
#-0.4602448 

se(zz$treat)
#[1] 0.2006413
  
  
  
  ##test signifcance of the overall response for each trait
y <- subset(data_subb, data_subb$trait == "number")
t.test(y$estimate, mu=0)
mean(y$estimate, na.rm=TRUE)
se(y$estimate)
#t = -1.4109, df = 7, p-value = 0.2011
#alternative hypothesis: true mean is not equal to 0
#95 percent confidence interval:
#  -0.4898612  0.1237479
#sample estimates:
 # mean of x 
#-0.1830567 

y <- subset(data_subb, data_subb$trait == "area", na.rm=TRUE)
t.test(y$estimate, mu=0)
mean(y$estimate, na.rm = TRUE)
se(y$estimate)
#data:  y$estimate
#t = 0.30168, df = 7, p-value = 0.7717
#alternative hypothesis: true mean is not equal to 0
#95 percent confidence interval:
#  -0.4357699  0.5632213
#sample estimates:
#  mean of x 
#0.0637257 





