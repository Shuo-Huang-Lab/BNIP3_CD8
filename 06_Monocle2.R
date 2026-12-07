library(Seurat)
library(ggplot2)
devtools::load_all("D:/R-4.1.3/R-4.1.3/monocle/")
#install.packages("D:/R-4.1.3/R-4.1.3/monocle/",repos = NULL, type = "source") 
library(monocle)
sc_data <- readRDS("bnip3_status.rds")
score <- read.csv("score.csv",header=T,check.names=F,row.names=1)
sc_data <- sc_data[, sc_data$anno %in% c("CD8-Teff-GZMK", "CD8-Tex-CXCL13","CD8-Tn-CCR7",'CD8-Trm-CD69')]

table(sc_data$anno)
data <- as(as.matrix(sc_data@assays$RNA@counts), 'sparseMatrix')
pd <- new('AnnotatedDataFrame', data = sc_data@meta.data)
fData <- data.frame(gene_short_name = row.names(data), row.names = row.names(data))
fd <- new('AnnotatedDataFrame', data = fData)
cds <- newCellDataSet(data, phenoData = pd, featureData = fd,expressionFamily = negbinomial.size(),
                      lowerDetectionLimit=0.5)

cds <- estimateSizeFactors(cds)
cds <- estimateDispersions(cds)


sel.clust = "anno"
sc_data<- SetIdent(sc_data, value = sel.clust)
deg.cluster <- FindAllMarkers(sc_data)
express_genes <- subset(deg.cluster,p_val_adj<0.05)$gene
cds <- setOrderingFilter(cds,express_genes)
table(cds@featureData@data[["use_for_ordering"]])
#plot_ordering_genes(cds)

cds_origninal <-cds
cds <- cds_origninal
cds <- reduceDimension(cds,max_components = 2,num_dim = 10,reduction_method = 'DDRTree',verbose = F,residualModelFormulaStr = "~patient.ID")#,residualModelFormulaStr = "~orig.ident")
cds <- orderCells(cds)
gs=c("BNIP3")
plot_cell_trajectory(cds,markers=gs,
                     use_color_gradient=T)#+facet_wrap(~Group)

plot_cell_trajectory(cds,color_by="Pseudotime",size=0.5,show_backbone=TRUE)#+facet_wrap(~Group)
plot_cell_trajectory(cds,color_by="anno",size=0.5,show_backbone=TRUE)#+facet_wrap(~Anno)
plot_cell_trajectory(cds,color_by="State",size=0.5,show_backbone=TRUE)#+facet_wrap(~group)#+ scale_color_gradient2(low='grey', mid = 'white', high = 'red')
cds <- orderCells(cds,root_state = 3) 

devtools::load_all("D:/R-4.1.3/R-4.1.3/monocle/")
library(ggridges)
library(RColorBrewer)
library(scales)
cds <- readRDS("c4_cds.rds")
plotdf=pData(cds)
write.csv(plotdf,"psudotime_meta.csv")

plotdf2=as.data.frame(t(cds@reducedDimS))
colnames(plotdf2)=c("Component_1","Component_2")
write.csv(plotdf2,"psedo_componet.csv")


###R4.2.2
library(monocle)
library(RColorBrewer)
library(ggplot2)
library(Seurat)
library(ggpubr)
library(tidyverse)
library(dplyr)
library(ggsignif)
library(patchwork)
library(tidydr)
library(ggforce)
library(ggrastr)
library(viridis)

plotdf <- read.csv("psedo_componet.csv",header = T,row.names = 1,check.names = F)
plotdf2 <- read.csv("psudotime_meta.csv",header = T,row.names = 1,check.names = F)

data_df <- cbind(plotdf,plotdf2)
cds <- readRDS("c4_cds.rds")
data_df <- read.csv("c4_data_df.csv",header = T,check.names = F,row.names = 1)
data_df$anno1 <- factor(data_df$anno1,levels = c("CD8-Tn-CCR7","CD8-Teff-GZMK","CD8-Trm-CD69","CD8-Tex-CXCL13"))

reduced_dim_coords <- reducedDimK(cds)

ca_space_df <- Matrix::t(reduced_dim_coords) %>%
  as.data.frame() %>%
  select_(prin_graph_dim_1 = 1, prin_graph_dim_2 = 2) %>%
  mutate(sample_name = rownames(.), sample_state = rownames(.))

dp_mst <- minSpanningTree(cds)

edge_df <- dp_mst %>%
  igraph::as_data_frame() %>%
  select_(source = "from", target = "to") %>%
  left_join(ca_space_df %>% select_(source="sample_name", source_prin_graph_dim_1="prin_graph_dim_1", source_prin_graph_dim_2="prin_graph_dim_2"), by = "source") %>%
  left_join(ca_space_df %>% select_(target="sample_name", target_prin_graph_dim_1="prin_graph_dim_1", target_prin_graph_dim_2="prin_graph_dim_2"), by = "target")

head(edge_df)

ggplot() +
  geom_point_rast(data = data_df, aes(x = Component_1,
                                      y = Component_2,
                                      color =Pseudotime),size=0.5)

p1 <-  ggplot() +
  geom_point_rast(data = data_df, aes(x = Component_1,
                                      y = Component_2,
                                      color =Pseudotime),size=0.7) +
  theme_bw()+
  theme_dr(arrow = grid::arrow(length = unit(0, "inches")))+
  theme(
    panel.background = element_blank(),
    panel.border = element_blank(),
    panel.grid = element_blank(),
    axis.ticks.length = unit(0.8, "lines"),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    axis.title = element_text(size=13,face = 'bold'),
    legend.title =element_text(size=12,face = 'bold'),
    legend.position = "bottom",
    legend.box = "horizontal",    # 多个图例横向并排
    legend.justification = "center" # 图例居中
  ) +
  geom_segment(aes_string(x="source_prin_graph_dim_1",
                          y="source_prin_graph_dim_2",
                          xend="target_prin_graph_dim_1",
                          yend="target_prin_graph_dim_2"),
               size=0.75, linetype="solid", na.rm=TRUE, data=edge_df)

p2 <-  ggplot() +
  geom_point_rast(data = data_df, aes(x = Component_1,
                                      y = Component_2,
                                      color =anno1),size=0.7) +
  scale_color_manual(values = c('#8c564b','#e377c2','#B5BD61','#aec7e8'))+
  theme_bw()+
  theme_dr(arrow = grid::arrow(length = unit(0, "inches")))+
  theme(
    panel.background = element_blank(),
    panel.border = element_blank(),
    panel.grid = element_blank(),
    axis.ticks.length = unit(0.8, "lines"),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    axis.title = element_text(size=13,face = 'bold'),
    legend.text = element_text(size=6,face = 'bold'),
    legend.title = element_blank(),
    legend.position = "bottom",
    legend.box = "horizontal",    
    legend.justification = "center" 
  ) +
  geom_segment(aes_string(x="source_prin_graph_dim_1",
                          y="source_prin_graph_dim_2",
                          xend="target_prin_graph_dim_1",
                          yend="target_prin_graph_dim_2"),
               size=1, linetype="solid", na.rm=TRUE, data=edge_df)+
  guides(color = guide_legend(override.aes = list(size = 2)))

data_df$anno2 <- data_df$anno1
data_df$anno2 <- factor(data_df$anno2,levels = c("CD8-Tex-CXCL13","CD8-Trm-CD69","CD8-Teff-GZMK","CD8-Tn-CCR7"))
p3 <- ggplot(data_df, aes(x=Pseudotime,y=anno2,fill = stat(x))) +
  geom_density_ridges_gradient(scale=1) +
  scale_fill_gradientn(name="Pseudotime",colors = colorRampPalette(rev(brewer.pal(10, "Spectral")))(99))+
  scale_y_discrete("")+
  theme_minimal()+
  theme(
    panel.grid = element_blank()
  )+
  theme(plot.title = element_text(hjust = 0.5, size = 15),
        axis.text.x = element_text(colour = "black", size = 12,face = "bold"),
        axis.text.y = element_text(colour = "black", size = 12,face = "bold"),
        axis.title.y = element_text(color = 'black', size = 12,face = "bold"),
        axis.title.x = element_text(color = 'black', size = 12,face = "bold"),
        legend.title = element_text(color = 'black', size = 12,face = "bold"),
        legend.text = element_text(color = 'black', size = 12,face = "bold"),
        axis.line = element_line(size = 1),
        legend.position = "bottom",
        legend.box = "horizontal",    
        legend.justification = "center" )

score <- read.csv("../得分/score.csv",header = T,check.names = F,row.names = 1)
score <- score[,26:27]
score <- score[rownames(data_df),]
data_df <- cbind(data_df,score)

p4 <-  ggplot() +
  geom_point_rast(data = data_df, aes(x = Component_1,
                                      y = Component_2,
                                      color =`Exhausted Score1`),size=0.7) + 
  scale_colour_gradientn(colors = colorRampPalette(rev(brewer.pal(10, "Spectral")))(99))+
  theme_bw()+
  labs(color = "Exhausted Score") +
  theme_dr(arrow = grid::arrow(length = unit(0, "inches")))+
  theme(
    panel.background = element_blank(),
    panel.border = element_blank(),
    panel.grid = element_blank(),
    axis.ticks.length = unit(0.8, "lines"),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    axis.title = element_text(size=13,face = 'bold'),
    legend.title =element_text(size=12,face = 'bold'),
    legend.position = "bottom",
    legend.box = "horizontal",    
    legend.justification = "center" 
  ) +
  geom_segment(aes_string(x="source_prin_graph_dim_1",
                          y="source_prin_graph_dim_2",
                          xend="target_prin_graph_dim_1",
                          yend="target_prin_graph_dim_2"),
               size=0.75, linetype="solid", na.rm=TRUE, data=edge_df)


p1|p2|p4|p3
mytheme <- theme(axis.title = element_text(size = 15),
                 axis.text.y = element_text(size = 12,colour = "black"),
                 axis.text.x = element_text(size = 12,colour = "black"),
                 plot.title = element_text(size = 14,
                                           hjust = 0.5),
                 legend.title = element_text(size = 13))


pd <- pData(cds)


pd$anno <- data_df[rownames(pd), "anno"]


pData(cds) <- pd

gs <- c('BNIP3')
plot_genes_in_pseudotime(cds[gs,],
                         color_by = "anno",
                         nrow= 1, 
                         cell_size = 2,
                         ncol = NULL,
                         panel_order = gs,
                         trend_formula = "~sm.ns(Pseudotime, df = 4)")+
  scale_color_manual(values = c('#8c564b','#e377c2','#B5BD61','#aec7e8'))+
  NoLegend()+mytheme

p2 <- plot_genes_in_pseudotime(cds[gs,],
                               color_by = "sample_type",
                               nrow= 1, cell_size = 2,
                               ncol = NULL )+
  scale_color_manual(values = c( "#d0211e","#5e3785"))+
  NoLegend()+
  mytheme
p1|p2

