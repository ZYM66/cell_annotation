from dotenv import load_dotenv
from mllmcelltype import interactive_consensus_annotation
import pandas as pd
from collections import defaultdict
import json



if __name__ == "__main__":
    keep_gene_count = 10

    success = load_dotenv("./.env")
    if not success:
        print("API ERROR")

    marker_genes_csv = pd.read_csv("./data/example.csv")
    marker_genes = defaultdict(list)
    for idx, row in marker_genes_csv.iterrows():
        count = 0
        for k, v in row.items():
            if k != "Cluster" and count < keep_gene_count:
                marker_genes[str(idx)].append(v)
                count += 1
            else:
                continue

    consensus_results = interactive_consensus_annotation(
        marker_genes=marker_genes, 
        species="human",  
        tissue="lung",  
        models=["GLM-4-Flash-250414", "GLM-4-Flash-250414", "GLM-4-Flash-250414"], 
        consensus_threshold=0.7      
    )
    with open("./data/output.json", "w") as f:
        f.write(json.dumps(consensus_results, indent=4, ensure_ascii=False))