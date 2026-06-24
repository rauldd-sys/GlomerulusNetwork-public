def main() -> None:
    ## TODO Clémence: prune the prior knowledge network based on cell-type specific coexpression
    CUTOFF_FILTER = 0.077
    TYPE_CORR = "total"
    #CUTOFF_FILTER = 0.077
    #TYPE_CORR = "partial" ## more stringent
    
    project_root = PROJECT_ROOT
    file_folder = project_root / "data" / "podocyte_data"
    network_fname = file_folder / "network_pkn_w_podocyte_genesets.tsv"
    network = pd.read_csv(network_fname, sep="\t")
    ## filter out at STRING_thres = 0.521
    network = network.loc[network["score"]>=STRING_ARGS["score"]]
    gene_lst = pd.concat((network["preferredName_A"], network["preferredName_B"]), axis=0).unique()
    counts_dir = file_folder / "normalized_counts_split"
    experiments = {
        name: {**cfg, "file": counts_dir / cfg["file"]}
        for name, cfg in EXPERIMENTS.items()
    }
    ## List of genes that we would like to keep in the (connected) prior knowledge network
    pert_genes = list(set(pd.read_csv("./pert_readout_uniq_genes.csv")["Gene"].tolist() + [g.split("_")[0] for g in experiments]))
    #print(pert_genes) 
    
    exp_lst = []
    for exp in experiments:
        exp_lst.append(pd.read_csv(experiments[exp]["file"], index_col=0))
    exp_df = exp_lst[0].join(exp_lst[1:], how="outer")
    exp_df = exp_df.loc[[g for g in gene_lst if (g in exp_df.index)]]
    exp_df = pd.concat((exp_df, pd.DataFrame([], index=[g for g in gene_lst if (g not in exp_df.index)], columns=exp_df.columns)), axis=0)
    exp_df = exp_df.loc[gene_lst]
    ## Compute the gene-pairwise co-expression matrix (excluding NaN values)
    if (TYPE_CORR=="total"):
        exp_df_corr = exp_df.T.corr(method="spearman")
    ## Compute the gene-pairwise partial co-expression matrix (excluding NaN values)
    else:
        import pingouin as pg ## requires pip install pingouin==0.6.1
        filter_exp_df = exp_df.dropna().T.astype(float)
        exp_df_corr = filter_exp_df.pcorr() 
        gene_not_in_list = [g for g in gene_lst if (g not in exp_df_corr.index)]
        exp_df_corr = pd.concat((exp_df_corr, pd.DataFrame([], index=gene_not_in_list, columns=exp_df_corr.columns).fillna(0)), axis=0)
        exp_df_corr = pd.concat((exp_df_corr, pd.DataFrame([], columns=gene_not_in_list, index=exp_df_corr.index).fillna(0)), axis=1)
        exp_df_corr = exp_df_corr.loc[gene_lst][gene_lst]
    exp_df_corr = exp_df_corr.round(5).fillna(0)
    #print(exp_df_corr)
    
    ## Compute the adjacency matrix with STRING scores
    adj_matrix = np.zeros((len(gene_lst), len(gene_lst)))
    exp_df_corr_vals = np.array(exp_df_corr.values)
    for i in network.index:
        a, b, s, d, sc = network.loc[i]
        ii, jj = gene_lst.tolist().index(a), gene_lst.tolist().index(b)
        if (d in [0,1]):
            adj_matrix[ii,jj] = (-1)**(s<1)*sc ## if we want matching signs
            if (s==2):
                exp_df_corr_vals[ii,jj] = abs(exp_df_corr_vals[ii,jj])
        if (d in [0,-1]):
            adj_matrix[jj,ii] = (-1)**(s<1)*sc ## if we want matching signs
            if (s==2):
                exp_df_corr_vals[jj,ii] = abs(exp_df_corr_vals[jj,ii])
    adj_df = pd.DataFrame(adj_matrix, index=gene_lst, columns=gene_lst)
    exp_df_corr = pd.DataFrame(exp_df_corr_vals, index=gene_lst, columns=gene_lst)
    #print(adj_df)
    
    ## Filter edges based on a cell-type specific filter (co-expression with matching signs) + prior knowledge from STRING
    filtered_edges = np.multiply(exp_df_corr, adj_df)
    ## Number of directed, unsigned edges before filtering (should match the number of edges in the initial network file)
    print((filtered_edges!=0).sum().sum())
    for g in ["RARRES1", "DES"]:
        print((g, [f(filtered_edges.loc[g]) for f in [np.min, len, np.max]], [f(filtered_edges[g]) for f in [np.min, len, np.max]]))
    filtered_edges[filtered_edges<CUTOFF_FILTER] = 0
    ## That gives the total number of directed, unsigned edges after filtering
    print((filtered_edges!=0).sum().sum())
    print([f(filtered_edges) for f in [np.min, np.median, np.mean, np.max]])
    
    from NORDic.UTILS.utils_grn import get_weakly_connected
    filtered_network = []
    for i, j in np.argwhere(filtered_edges.values!=0).tolist():
        sign = network.loc[((network["preferredName_A"]==filtered_edges.index[i])&(network["preferredName_B"]==filtered_edges.columns[j]))|((network["preferredName_B"]==filtered_edges.index[i])&(network["preferredName_A"]==filtered_edges.columns[j]))]["sign"]
        assert sign.shape==(1,)
        sign = sign.values[0]
        direction = 1 ## given
        edge = [filtered_edges.index[i], filtered_edges.columns[j], sign, direction, abs(filtered_edges.values[i,j])]
        filtered_network.append(edge)
    filtered_network = pd.DataFrame(filtered_network, index=range(len(filtered_network)), columns=["preferredName_A", "preferredName_B", "sign", "directed", "score"])   
    components = get_weakly_connected(filtered_network, gene_lst, score_col="score")
    for c in components:
        is_gene = any([g in c for g in pert_genes])
        if (is_gene):
            ls = set([g for g in pert_genes if (g in c)])
            print((len(c), len(ls), ls))
        #else:
        #    print(len(c))
    filtered_network.to_csv(f"./filtered_network_{TYPE_CORR}_{CUTOFF_FILTER}.tsv", sep="\t")
    
    from NORDic.UTILS.utils_plot import influences2graph
    ## Plots all edges regardless of their direction and signs
    influences2graph(filtered_edges, f"./network_filtered_{TYPE_CORR}_{CUTOFF_FILTER}", optional=False, compile2png=True, engine=["sfdp","dot"][0])
    from IPython.display import Image
    Image(filename=f'./network_filtered_{TYPE_CORR}_{CUTOFF_FILTER}.png')
    
    exit()
