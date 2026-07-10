```mermaid
flowchart TD
    ext1["Mudata + TFs
    GEX, ACC, TF list"]:::ext
    ext2["Search space
    gene search space"]:::ext
    ext3["Motif hits
    ctx + dem hdf5"]:::ext

    s1["TF-gene linking
    TF_to_gene.py :: calculate_TFs_to_genes_relationships"]:::stage
    s2["Region-gene linking
    enhancer_to_gene.py :: calculate_regions_to_genes_relationships"]:::stage
    s3["Cistrome building
    cistarget_wrangling.py :: get_and_merge_cistromes"]:::stage
    s4["GRN builder
    gsea_approach.py :: build_grn"]:::stage
    s5["eRegulon AUC scoring
    eregulon_enrichment.py :: score_eRegulons"]:::stage
    out["AUCell matrices
    gene-based + region-based"]:::out

    ext1 --> s1
    ext2 --> s2
    ext3 --> s3
    s1 -- "adjacency table (TF, target, importance)" --> s4
    s2 -- "adjacency table (region, target, importance)" --> s4
    s3 -- "cistromes (direct + extended AnnData)" --> s4
    s4 -- "eRegulon table (direct + extended)" --> s5
    s5 --> out

    classDef ext fill:#F1EFE8,stroke:#5F5E5A,color:#2C2C2A
    classDef stage fill:#E1F5EE,stroke:#0F6E56,color:#04342C
    classDef out fill:#EEEDFE,stroke:#534AB7,color:#26215C
```