setwd("D:\\xunicpan\\passsinglecell")
options(stringsAsFactors = F)
sce_mac=readRDS('v5.rds')
library(ggsci)
library(dplyr) 
library(future)
library(Seurat)
library(clustree)
library(cowplot)
library(data.table)
library(ggplot2)
library(patchwork)
library(stringr)
library(Matrix)
# 提取UMAP坐标
umap <- Embeddings(sce_mac, reduction = "umap")

# 提取meta信息
meta <- sce_mac@meta.data

df <- cbind(umap, meta)
head(df)
df <- df[, c("umap_1", "umap_2", "celltype_fine")]
head(df)
# 改列名
colnames(df) <- c("UMAP_1", "UMAP_2", "Cluster")

df$label <- ""   # ！！！！！！！！！！！！！
head(df)


color <- c(
  "#E41A1C", # 红
  "#377EB8", # 蓝
  "#4DAF4A", # 绿
  "#984EA3", # 紫
  "#FF7F00", # 橙
  "#A65628", # 棕
  "#F781BF", # 粉
  "#999999", # 灰
  "#66C2A5", # 青绿
  "#FC8D62", # 暖橙
  "#8DA0CB", # 靛蓝
  "#E78AC3", # 玫红
  "#A6D854"  # 黄绿
)


library(ggh4x)
p <- ggplot(df, aes(x = UMAP_1, y = UMAP_2, color = Cluster)) +
  geom_point(size = 0.3,shape = 16, stroke = 0) +#改size 
  scale_color_manual(values = color) +
  facet_grid(~label) + 
  theme_classic() + 
  theme( plot.background = element_blank(),
         panel.grid.major = element_blank(), 
         panel.grid.minor = element_blank(),  
         axis.title.x = element_blank(),
         axis.title.y = element_blank(), 
         axis.text = element_blank(), 
         axis.ticks = element_blank(), 
         axis.line = element_line(colour = "black", size = 0.3, 
                                  arrow = arrow(length = unit(0.1, "cm"))), 
         strip.background = element_rect(fill = 'white',##每种细胞换一个
                                         color=NA),
         strip.placement = 'outside',
         strip.text = element_text(size = 8),
         legend.position = "none",
         aspect.ratio = 1) +
  scale_x_continuous(limits = c(min(df$UMAP_1), max(df$UMAP_1)) ) + 
  scale_y_continuous(limits = c(min(df$UMAP_2), max(df$UMAP_2)) )  
ggsave(filename = "映射Umap.pdf",height = 2,width = 2,plot = p,dpi = 600,bg = "white")



ggplot(data = df, aes(x = UMAP_1, y = UMAP_2, color = Cluster)) +
  geom_point(size = 0, shape = 16,stroke = 0) +
  theme_void()+
  scale_color_manual(values = color, name = '') +
  theme( aspect.ratio = 1,
         legend.position = 'bottom' ) +
  guides(color = guide_legend( ncol = 2, 
                               override.aes = list(size = 2, alpha = 1) )) +
  theme(legend.text = element_text(size = 5),
        legend.spacing.y = unit(0, 'cm'),
        legend.key.height = unit(0,"cm"),
        legend.box.spacing = unit(0, 'cm'))

ggsave( "映射legend.pdf", width = 2, height = 2, dpi = 500 )
