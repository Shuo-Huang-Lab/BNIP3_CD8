import scanpy as sc
import omicverse as ov
import pandas as pd
import matplotlib.pyplot as plt
adata=sc.read("anno.h5ad")

# Fig2A CD45+ cells BNIP3 group
keep_clusters = ['B','CD4+ T','CD8+ T',"DC",'Macrophage','Mast','Monocyte','NK','Neutrophil','Plasma','Treg','pDC']
keep_clusters = ['B','CD4+ T','CD8+ T',"DC",'Macrophage','Mast','Monocyte','NK','Neutrophil','Plasma','Treg','pDC']
CD45 = adata[adata.obs['largeanno'].isin(keep_clusters)].copy()
adata=CD45
keep_clusters = ['Tumor']
T = adata[adata.obs['sample.origin'].isin(keep_clusters)].copy()
adata=T

bnip3_expr = adata[:, "BNIP3"].X.toarray().flatten() if hasattr(adata[:, "BNIP3"].X, "toarray") else adata[:, "BNIP3"].X.flatten()

df = pd.DataFrame({
     "patient.ID": adata.obs["patient.ID"],
     "BNIP3_expr": bnip3_expr,
     "is_expressed": bnip3_expr > 0
 })

res = df.groupby("patient.ID").agg(
     n_cells=("patient.ID", "count"),
     BNIP3_mean=("BNIP3_expr", "mean"),
     BNIP3_pct=("is_expressed", "mean")
 ).reset_index()

# FigS2 CD8+T cells BNIP3 group
adata=sc.read("CD8_anno.h5ad")

gene = "BNIP3"
expr = adata[:, gene].X.toarray().flatten() 
if hasattr(adata[:,gene].X, "toarray") else np.array(adata[:,gene].X).flatten()

threshold = 0
adata.obs['BNIP3_status'] = np.where(expr > threshold, "BNIP3_pos", "BNIP3_neg")
print(adata.obs['BNIP3_status'].value_counts())

classcal_marker={"gene":["PDCD1",'LAG3','HAVCR2','TIGIT','CTLA4']}
sc.pl.dotplot(adata, classcal_marker, 'BNIP3_status',dendrogram=True,standard_scale='var',show=False,save="BNIP3_status_ICI.png",cmap='RdBu_r')

Teff_gene=[ 'FAS','FASLG','CD44','CD69','CD38','NKG7','KLRB1','KLRD1',
'KLRF1','KLRG1','KLRK1','FCGR3A','CX3CR1','CD300A','FGFBP2','ID2',
'ID3','PRDM1','RUNX3','TBX21','ZEB2','BATF','IRF4','NR4A1','NR4A2',
'NR4A3','PBX3','ZNF683','HOPX','FOS','FOSB','JUN','JUNB','JUND',
'STAT1','STAT2','STAT5A','STAT6','STAT4','EOMES']
sc.tl.score_genes(adata,gene_list=eff_gene, score_name='Effector Score')
fig, ax = plt.subplots(figsize=(6, 5))
sc.pl.violin(adata,keys=['Effector Score'],groupby='BNIP3_status',stripplot=False,ax=ax,inner='box',show=False)
plt.tight_layout()
fig.savefig('Teff.png')

Tex_gene=['PDCD1','CXCL13','LAG3','HAVCR2','CXCR6','GAPDH','PTMS','TOX',\
'CD82','ACTB','GZMB','GZMA','ITM2A','SIRPG','TIGIT','RGS1',\
'PGAM1','COTL1','FKBP1A','RAB27A','RAC2','RBPJ','ALOX5AP','ARPC1B',\
'LSP1','PRF1','CCL3','RHOA','CD2']
sc.tl.score_genes(adata,gene_list=Tex_gene, score_name='Exhausted Score')
fig, ax = plt.subplots(figsize=(6, 5))
sc.pl.violin(adata,keys=['Exhausted Score'],groupby='BNIP3_status',stripplot=False,ax=ax,inner='box',show=False)
plt.tight_layout()
fig.savefig('Tex.png')

Tcyto_gene=['GZMB','NKG7','GZMH','GZMA','CCL5','PRF1','CD8A','LAG3',\
'CCL4','GNLY','CD8B','HLA-DRB1','CST7','CD63','PTMS','HLA-DRA',\
'CCL3','CCL4L2','HCST','HLA-DQA1','IFITM2','HLA-DPB1','APOBEC3G','HLA-DPA1',\
'KLRD1','SH3BGRL3','CTSW','VCAM1','HAVCR2']
sc.tl.score_genes(adata,gene_list=Tcyto_gene, score_name='Cytotoxicity Score')
fig, ax = plt.subplots(figsize=(6, 5))
sc.pl.violin(adata,keys=['Cytotoxicity Score'],groupby='BNIP3_status',stripplot=False,ax=ax,inner='box',show=False)
plt.tight_layout()
fig.savefig('Tcyto.png')

# Fig3 CD8+ T cells BNIP3 group
if "BNIP3" not in adata.var_names:
raise ValueError("BNIP3 不在基因列表，请检查基因名大小写")

bnip3_expr = adata[:, "BNIP3"].X.toarray().flatten() if hasattr(adata[:, "BNIP3"].X, "toarray") else adata[:, "BNIP3"].X.flatten()

df_tmp = pd.DataFrame({
"sample_id": adata.obs["sample.ID"],
"BNIP3": bnip3_expr
})

df = pd.DataFrame({
     "patient.ID": adata.obs["patient.ID"],
     "BNIP3_expr": bnip3_expr,
     "is_expressed": bnip3_expr > 0
 })

res = df.groupby("patient.ID").agg(
     n_cells=("patient.ID", "count"),
     BNIP3_mean=("BNIP3_expr", "mean"),
     BNIP3_pct=("is_expressed", "mean")
 ).reset_index()

