import scanpy as sc
import omicverse as ov
import pandas as pd
import matplotlib.pyplot as plt
adata=sc.read("all.h5ad")

# Filter low-quality cells
sc.pp.calculate_qc_metrics(adata,inplace=True,log1p=True)

sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_cells(adata, min_counts=500)

adata_filt = adata[
    adata.obs["pct_counts_mito"] < 25
].copy()

adata=adata_filt

# Single-cell data normalization, integration, and clustering
adata = adata.copy()
adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata,target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata,n_top_genes=3000,flavor="seurat_v3",layer = "counts")
adata = adata[:,adata.var["highly_variable"]==True]
sc.pp.regress_out(adata,keys=['total_counts'])

sc.pp.scale(adata,max_value=10)
sc.pp.pca(adata, n_comps = 100)
import scanpy.external as sce
sce.pp.harmony_integrate(adata,key="sample.ID",max_iter_harmony=50)
adata.__dict__['_raw'].__dict__['_var'] = adata.__dict__['_raw'].__dict__['_var'].rename(columns={'_index': 'features'})

sc.pp.neighbors(adata,n_neighbors=30,n_pcs=50,random_state=1,use_rep='X_pca_harmony')
sc.tl.umap(adata, min_dist=0.5)
sc.tl.leiden(adata, resolution=0.5)
ov.utils.embedding(adata,basis='X_umap',color=['leiden'],frameon='small',show=False,save='leiden.png')
adata.write("pro.h5ad")

# Find DEG
sc.tl.rank_genes_groups(adata, groupby='leiden', method='wilcoxon')
import pandas as pd
celltype=adata.obs['leiden'].unique().tolist()
deg=sc.get.rank_genes_groups_df(adata,group=celltype)

sig_genes = deg[
(deg['pvals_adj'] < 0.05) & 
(abs(deg['logfoldchanges']) > 1)
]

sig_genes.to_csv('./all_deg.csv')

# Annotation
cluster2annotation = {
'0':'CD4+ T',
'1':'CD8+ T',
'2':'Epithelial',
'3':'B',
'4':'Macrophage',
'5':'Treg',
'6':'Fibroblast',
'7':'Plasma',
'8':'Monocyte',
'9':'NK',
'10':'Epithelial',
'11':'Plasma',
'12':'Endothelial',
'13':'Plasma',
'14':'Fibroblast',
'15':'Fibroblast',
'16':'DC',
'17':'Epithelial',
'18':'Fibroblast',
'19':'Fibroblast',
'20':'Mast'
}

adata.obs['anno'] = adata.obs['leiden'].map(cluster2annotation).astype('category')

classcal_marker={
"CD8+ T":["CD8A","CD8B",'GZMA'],
"NK":['KLRD1' , "KLRF1",'GNLY'],
"CD4+ T":['LEF1','CD40LG','IL7R'], 
"Treg":['FOXP3','TIGIT','IL2RA'],
"B":['BANK1','MS4A1',"CD79A"],
'Plasma':['MZB1','DERL3','IGHG1'],
"Monocyte":["VCAN","CD14","FCGR3A"],
"Macrophage":["C1QA","C1QB","C1QC"],
"Mast":["TPSAB1","TPSB2","CPA3"],
"DC":["CD1C","IRF7",'LILRA4'],
"Epithelial":["EPCAM","KRT8","KRT18"],
"Fibroblast":["DCN","LUM","COL1A1"],
"Endothelial":["PECAM1","PLVAP",'VWF'],
}

sc.pl.dotplot(adata, classcal_marker, 'anno',dendrogram=False,standard_scale='var',show=False,save="marker_anno.pdf",categories_order=new_order,cmap='RdBu_r')

check=["CD8A",'KLRD1','CD40LG','FOXP3','BANK1','MZB1','VCAN','C1QA',"TPSB2",'CD1C','EPCAM','COL1A1','PLVAP']
ov.utils.embedding(adata,basis='X_umap',color=check,frameon='small', show=False, save='check.png')

# UMAP plot
ov.utils.embedding(adata,basis='X_umap',color=['anno'],frameon='small',show=False,save='anno.png')
ov.utils.embedding(adata,basis='X_umap',color=['dataset'],frameon='small',show=False,save='dataset.png')
adata.write("anno.h5ad")

# CD8 annotation
classcal_marker={
"Cell Type":['CD3D',"CD3E","CD8A","CD8B"],
"Naïve":['LEF1',"TCF7",'SELL','CCR7'],
"Cytotoxic":["GNLY","NKG7","IFNG","GZMA","GZMB","GZMH","GZMK"],
"Effector memory":['S100A4','ANXA1'], 
"Tissue resident":['CD69','ITGAE','CXCR6'],
"Exhausted":["CXCL13", "LAG3", "HAVCR2", "PDCD1","TIGIT"],
}

sc.pl.dotplot(adata, classcal_marker, 'anno',dendrogram=False,standard_scale='var',show=False,save="cd8_marker_anno.png",categories_order=new_order,cmap='RdBu_r')

new_order=['CD8-Tn-CCR7','CD8-Teff-GZMK','CD8-Trm-CD69','CD8-MAIT-SLC4A10','CD8-Tex-CXCL13']
adata.obs['anno']=adata.obs['anno'].cat.reorder_categories(new_order)
sc.pl.dotplot(adata, classcal_marker, 'anno',dendrogram=False,standard_scale='var',show=False,save="cd8_marker_anno.png",categories_order=new_order,cmap='RdBu_r')


ov.utils.embedding(adata,basis='X_umap',color=['anno'],frameon='small',show=False,save='cd8_anno.png')
adata.write("CD8_anno.h5ad")
