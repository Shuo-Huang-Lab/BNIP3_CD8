#Fig1C BNIP3 Survival
#GSE39582
exp <- read.csv("GSE39582_normalized_exp.csv",header = T,check.names = F,row.names = 1)
BNIP3 <- exp['BNIP3',]
BNIP3 <- as.data.frame(t(BNIP3))
clinical <- read.csv("GSE39582_clinical.csv",header = T,check.names = F,row.names = 1)
clinical <- clinical[rownames(BNIP3), ]
identical(rownames(clinical), rownames(BNIP3))
data <- cbind(clinical,BNIP3)

sub <- data[,c(21,11:14)]
sub <- na.omit(sub)
sub$group <- ifelse(sub$BNIP3>median(sub$BNIP3) , 'High', 'Low')

sub <- sub_raw
library(survminer)

cut <- surv_cutpoint(
  sub,
  time="OS time",
  event="OS event",
  variables="BNIP3"
)
cut$cutpoint #4.5119

#OS:4.9 PFS:4.5119
sub$group2 <- ifelse(
  sub$BNIP3 > 4.5119,
  "High",
  "Low"
)
table(sub$group2)

sub_1 <- sub[,c(8,2,3)]
colnames(sub_1)
colnames(sub_1) <- c("Group","event","time")
sub_1$event <- as.numeric(sub_1$event)
sub_1$time <- as.numeric(sub_1$time)
sub_1 <- subset(sub_1, Group %in%   c('Low','High'))

library(survival)
library(survminer)
sfit <- survfit(Surv(time,event) ~ Group,
                data = sub_1)
coxph(
  Surv(time, event) ~ BNIP3,
  data=sub
)

summary(
  coxph(
    Surv(CSS_time, CSS_status) ~ SOX9,
    data=sub
  )
)

custom_theme <- function() {
  theme_survminer() %+replace%
    theme(
      plot.title=element_text(hjust=0.5,face = "bold",size = 15)
    )
}

ggsurvplot(sfit,pval = T,palette = c('#C42238','#066190'),surv.median.line = "hv",data = sub_1,risk.table=F,title='GSE39582-PFS',
           ggtheme=custom_theme(),size = 1,
           legend.labs = c("High","Low"),
           font.x = c(15,  "black"), 
           font.y = c(15, "black"), 
           font.tickslab = c(12, "black"),
           pval.size = 6,tables.y.text = FALSE
)


################BNIP3-CD8+ T survival################
###########GSE17538
library(GSVA)
library(survival)
library(survminer)
library(dplyr)
data <- read.csv("bnip3_deg.csv",header = T,check.names = F,row.names = 1)
data$gene <- rownames(data)
BNIP3neg_up <- data %>%
  filter(avg_log2FC > 0, p_val_adj < 0.05) %>%
  pull(gene)

exp <- read.csv("GSE17538_normalized_exp.csv",header = T,check.names = F,row.names = 1)
clinical <- read.csv("GSE17538_clinical.csv",header = T,
                     check.names = F,row.names = 1)

gene=BNIP3neg_up[BNIP3neg_up %in% rownames(exp)]
gene <- unique(gene)
cgl = list(cg=gene)
library(GSVA)
library(GSEABase)  
geneSet <- GeneSetCollection(mapply(function(geneIds, keggId) {
  GeneSet(geneIds, geneIdType=EntrezIdentifier(),
          collectionType=KEGGCollection(keggId),
          setName=keggId)
}, cgl, names(cgl)))
geneSet
data <- as.matrix(exp)
dat.gsva <- gsva( data , geneSet, 
                  mx.diff=TRUE, verbose=FALSE,
                  parallel.sz= 8) 
dat.gsva =dat.gsva[1,]
dat.gsva <- as.data.frame(dat.gsva)

all <- cbind(dat.gsva,clinical)
all <- na.omit(all)

all$os_event=ifelse(all$`overall_event (death from any cause)`=='no death',0,1)
all$dfs_event=ifelse(all$`dfs_event (disease free survival; cancer recurrence)`=='no recurrence',0,1)
all$dss_event=ifelse(all$`dss_event (disease specific survival; death from cancer)`=='no death ',0,1)

library(survminer)
colnames(all)
###os
os <- all[,c(1,12,14)]
os <- na.omit(os)
cut <- surv_cutpoint(
  os,
  time="overall survival follow-up time",
  event="os_event",
  variables="dat.gsva"
)
cut$cutpoint
os$group <- ifelse(
  os$dat.gsva > 0.5347536,
  "High",
  "Low"
)

colnames(os)
os <- os[,c(4,2,3)]
colnames(os)
colnames(os) <- c("group","time","event")
os$time <- as.numeric(os$time)
library(survival)
library(survminer)
sfit <- survfit(Surv(time, event) ~ group,
                data = os)
custom_theme <- function() {
  theme_survminer() %+replace%
    theme(
      plot.title=element_text(hjust=0.5,face = "bold",size = 15)
    )
}
ggsurvplot(sfit,pval = T,surv.median.line = "hv",data = os,risk.table=T,title='GSE17538-OS',
           legend.labs=c("BNIP3_neg_High","BNIP3_neg_low"),palette = c("#F37C61", "#306778"),
           ggtheme=custom_theme(),size = 1.5,legend.title="",
           font.x = c(15,  "bold","black"), #x轴标签的字体大小，斜体和颜色
           font.y = c(15, "bold","black"), #y轴的字体大小，颜色
           font.tickslab = c(12,"bold", "black"),#更改刻度标签的字体大小，样式和颜色
           legend = 'top',pval.size = 7)

###dfs
colnames(all)
dfs <- all[,c(1,6,15)]
dfs <- na.omit(dfs)
cut <- surv_cutpoint(
  dfs,
  time="dfs_time",
  event="dfs_event",
  variables="dat.gsva"
)
cut$cutpoint
dfs$group <- ifelse(
  dfs$dat.gsva > -0.2996955,
  "High",
  "Low"
)

colnames(dfs)
dfs <- dfs[,c(4,2,3)]
colnames(dfs)
colnames(dfs) <- c("group","time","event")
dfs$time <- as.numeric(dfs$time)
library(survival)
library(survminer)
sfit <- survfit(Surv(time, event) ~ group,
                data = dfs)
custom_theme <- function() {
  theme_survminer() %+replace%
    theme(
      plot.title=element_text(hjust=0.5,face = "bold",size = 15)
    )
}
ggsurvplot(sfit,pval = T,surv.median.line = "hv",data = dfs,risk.table=T,title='GSE17538-DFS',
           legend.labs=c("BNIP3_neg_High","BNIP3_neg_low"),palette = c("#F37C61", "#306778"),
           ggtheme=custom_theme(),size = 1.5,legend.title="",
           font.x = c(15,  "bold","black"), #x轴标签的字体大小，斜体和颜色
           font.y = c(15, "bold","black"), #y轴的字体大小，颜色
           font.tickslab = c(12,"bold", "black"),#更改刻度标签的字体大小，样式和颜色
           legend = 'top',pval.size = 7)

###dss
colnames(all)
dss <- all[,c(1,8,16)]
dss <- na.omit(dss)
cut <- surv_cutpoint(
  dss,
  time="dss_time",
  event="dss_event",
  variables="dat.gsva"
)
cut$cutpoint
dss$group <- ifelse(
  dss$dat.gsva > 0.5014628,
  "High",
  "Low"
)

colnames(dss)
dss <- dss[,c(4,2,3)]
colnames(dss)
colnames(dss) <- c("group","time","event")
dss$time <- as.numeric(dss$time)
library(survival)
library(survminer)
sfit <- survfit(Surv(time, event) ~ group,
                data = dss)
custom_theme <- function() {
  theme_survminer() %+replace%
    theme(
      plot.title=element_text(hjust=0.5,face = "bold",size = 15)
    )
}
ggsurvplot(sfit,pval = T,surv.median.line = "hv",data = dss,risk.table=T,title='GSE17538-DSS',
           legend.labs=c("BNIP3_neg_High","BNIP3_neg_low"),palette = c("#F37C61", "#306778"),
           ggtheme=custom_theme(),size = 1.5,legend.title="",
           font.x = c(15,  "bold","black"), #x轴标签的字体大小，斜体和颜色
           font.y = c(15, "bold","black"), #y轴的字体大小，颜色
           font.tickslab = c(12,"bold", "black"),#更改刻度标签的字体大小，样式和颜色
           legend = 'top',pval.size = 7)

###########GSE161158
library(GSVA)
library(survival)
library(survminer)
library(dplyr)
data <- read.csv("bnip3_deg.csv",header = T,check.names = F,row.names = 1)
data$gene <- rownames(data)
BNIP3neg_up <- data %>%
  filter(avg_log2FC > 0, p_val_adj < 0.05) %>%
  pull(gene)

exp <- read.csv("D:/A-博士/CRC预后/GSE161158_normalized_exp.csv",header = T,check.names = F,row.names = 1)
clinical <- read.csv("D:/A-博士/CRC预后/GSE161158_clinical.csv",header = T,
                     check.names = F,row.names = 1)

gene=BNIP3neg_up[BNIP3neg_up %in% rownames(exp)]
gene <- unique(gene)
cgl = list(cg=gene)
library(GSVA)
library(GSEABase)  
geneSet <- GeneSetCollection(mapply(function(geneIds, keggId) {
  GeneSet(geneIds, geneIdType=EntrezIdentifier(),
          collectionType=KEGGCollection(keggId),
          setName=keggId)
}, cgl, names(cgl)))
geneSet
data <- as.matrix(exp)
dat.gsva <- gsva( data , geneSet, 
                  mx.diff=TRUE, verbose=FALSE,
                  parallel.sz= 8) 
dat.gsva =dat.gsva[1,]
dat.gsva <- as.data.frame(dat.gsva)

all <- cbind(dat.gsva,clinical)

all <- na.omit(all)

colnames(all)

###dfs
colnames(all)
dfs <- all[,c(1,5,6)]
dfs <- na.omit(dfs)
cut <- surv_cutpoint(
  dfs,
  time="DFS_time",
  event="DFS_event",
  variables="dat.gsva"
)
cut$cutpoint
dfs$group <- ifelse(
  dfs$dat.gsva > -0.3798242,
  "High",
  "Low"
)

colnames(dfs)
dfs <- dfs[,c(4,2,3)]
colnames(dfs)
colnames(dfs) <- c("group","time","event")
dfs$time <- as.numeric(dfs$time)
library(survival)
library(survminer)
sfit <- survfit(Surv(time, event) ~ group,
                data = dfs)
custom_theme <- function() {
  theme_survminer() %+replace%
    theme(
      plot.title=element_text(hjust=0.5,face = "bold",size = 15)
    )
}
ggsurvplot(sfit,pval = T,surv.median.line = "hv",data = dfs,risk.table=T,title='GSE161158-DFS',
           legend.labs=c("BNIP3_neg_High","BNIP3_neg_low"),palette = c("#F37C61", "#306778"),
           ggtheme=custom_theme(),size = 1.5,legend.title="",
           font.x = c(15,  "bold","black"), #x轴标签的字体大小，斜体和颜色
           font.y = c(15, "bold","black"), #y轴的字体大小，颜色
           font.tickslab = c(12,"bold", "black"),#更改刻度标签的字体大小，样式和颜色
           legend = 'top',pval.size = 7)
