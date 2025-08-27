import scanpy as sc
from mllmcelltype import annotate_clusters, interactive_consensus_annotation
import json
from dotenv import load_dotenv

if __name__ == "__main__":
    adata = sc.read_h5ad('./data/h5ad/HumanCortex.h5ad')

    success = load_dotenv("./.env")
    if not success:
        print("API ERROR")
    if 'leiden' not in adata.obs.columns:
        print("计算leiden聚类以识别细胞群体...")
        if 'log1p' not in adata.uns:
            sc.pp.normalize_total(adata, target_sum=1e4)  # 标准化到每个细胞10,000个计数
            sc.pp.log1p(adata)  # Log转换标准化计数

        # 降维：为scRNA-seq数据计算PCA
        if 'X_pca' not in adata.obsm:
            sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)  # 选择信息性基因
            sc.pp.pca(adata, use_highly_variable=True)  # 计算主成分

        # 细胞聚类：计算邻域图并执行Leiden社区检测
        sc.pp.neighbors(adata, n_neighbors=10, n_pcs=30)  # 构建用于聚类的KNN图
        sc.tl.leiden(adata, resolution=0.8) 
        print(f"Leiden聚类完成，识别出{len(adata.obs['leiden'].cat.categories)}个不同的细胞群体")
        
    sc.tl.rank_genes_groups(adata, 'leiden', method='wilcoxon')

    marker_genes = {}
    for i in range(len(adata.obs['leiden'].cat.categories)):
        genes = [adata.uns['rank_genes_groups']['names'][str(i)][j] for j in range(10)]
        marker_genes[str(i)] = genes


    consensus_results = interactive_consensus_annotation(
        marker_genes=marker_genes,  
        species="human",        
        tissue="cortex",          
        models=["GLM-4-Flash-250414", "GLM-4-Flash-250414", "GLM-4-Flash-250414"], 
        consensus_threshold=0.7
    )
    with open("./data/output_cortex.json", "w") as f:
        f.write(json.dumps(consensus_results, indent=4, ensure_ascii=False))
