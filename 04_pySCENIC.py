#python
#omicverse_gpu
###loom文件制备
import os,sys
import loompy as lp
import numpy as np
import pandas as pd
os.getcwd()
os.listdir(os.getcwd())
counts=pd.read_csv("./counts.csv",index_col = 0, header = 0)
features = counts.index.tolist()
barcodes = counts.columns.tolist()
#loom行属性：用于存储与基因相关的元数据。这些属性可以包括基因名称、基因长度、基因所属的染色体等信息。
#loom列属性：存储与细胞相关的元数据。例如细胞类型等信息。
row_attrs = {'Gene':np.array(features)}
col_attrs = {'CellID':np.array(barcodes)}
lp.create("./counts.loom", counts.values,row_attrs,col_attrs)

#python
#pyscenic
# grn
pyscenic grn \
  --num_workers 20 \
  --output  grn_output.tsv \
  --method grnboost2 \
 counts.loom \
 /./pyscenic/cisTarget_databases/human/allTFs_hg38.txt



# ctx
pyscenic ctx \
grn_output.tsv \
/./pyscenic/cisTarget_databases/human/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather \
/./pyscenic/cisTarget_databases/human/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather \
  --annotations_fname /./pyscenic/cisTarget_databases/human/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl \
  --expression_mtx_fname counts.loom \
  --mode "dask_multiprocessing" \
  --output ctx.csv \
  --num_workers 20 \
  --mask_dropouts


#  第三步 AUCell
pyscenic aucell \
  counts.loom  \
  ctx.csv \
  --output aucell.loom \
  --num_workers 15


