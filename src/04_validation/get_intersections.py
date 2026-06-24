import pandas as pd
import argparse
import itertools
import os

def parse_args():
    parser = argparse.ArgumentParser(description="Generate detailed intersection summaries from comparison CSVs.")
    parser.add_argument("input", type=str, help="Path to the comparison CSV file")
    parser.add_argument("--output", "-o", type=str, default="intersections_summary.txt", help="Output text file path")
    parser.add_argument("--gene-col", type=str, default="Gene", help="Column containing the gene names")
    return parser.parse_args()

def main():
    args = parse_args()
    
    if not os.path.exists(args.input):
        print(f"Error: {args.input} does not exist.")
        return

    sep = '\t' if args.input.endswith('.tsv') else ','
    df = pd.read_csv(args.input, sep=sep)
    
    if args.gene_col not in df.columns:
        print(f"Error: '{args.gene_col}' column not found in data.")
        return
        
    # Auto-detect binary 0/1 columns
    valid_cols = []
    for col in df.columns:
        if col == args.gene_col: continue
        unique_vals = set(df[col].dropna().astype(str).unique())
        if unique_vals.issubset({'0', '1', '0.0', '1.0'}):
            valid_cols.append(col)
            
    if not valid_cols:
        print("Could not find any binary comparison columns.")
        return

    # Gather sets
    sets = {}
    for col in valid_cols:
        genes = set(df[df[col].astype(str).isin(['1', '1.0'])][args.gene_col].dropna().astype(str))
        sets[col] = genes
        
    # Write report
    with open(args.output, "w") as f:
        f.write(f"Intersection Summary for: {os.path.basename(args.input)}\n")
        f.write("=" * 60 + "\n\n")
        
        f.write("=== OVERALL SET COUNTS ===\n")
        for col in valid_cols:
            f.write(f"{col}: {len(sets[col])} genes\n")
            
        f.write("\n" + "=" * 60 + "\n\n")
        f.write("=== PAIRWISE SHARING ===\n")
        f.write("(Shows how many genes overlap between any two sets)\n\n")
        
        for c1, c2 in itertools.combinations(valid_cols, 2):
            intersect = sets[c1].intersection(sets[c2])
            f.write(f"[{c1}] & [{c2}] -> {len(intersect)} overlapping genes\n")
            if len(intersect) > 0:
                f.write(f"    Genes: {', '.join(sorted(list(intersect)))}\n")
                
        f.write("\n" + "=" * 60 + "\n\n")
        f.write("=== EXACT COMBINATIONS (UPSET STYLE) ===\n")
        f.write("(Shows genes that exist *strictly* in specific combinations of sets, and nowhere else)\n\n")
        
        # Build binary signatures for each row
        df_binary = df[valid_cols].apply(pd.to_numeric, errors='coerce').fillna(0).astype(int)
        df['pattern'] = df_binary.apply(lambda row: tuple(row), axis=1)
        
        # Group by these binary patterns
        for pattern, group in df.groupby('pattern'):
            # Skip the pattern where it's 0 everywhere (not in any set)
            if sum(pattern) == 0:
                continue
                
            present_in = [valid_cols[i] for i, val in enumerate(pattern) if val == 1]
            f.write(f"Strictly contained in [{', '.join(present_in)}]: {len(group)} genes\n")
            
            genes = sorted(group[args.gene_col].astype(str).tolist())
            f.write(f"    Genes: {', '.join(genes)}\n\n")
            
    print(f"Success! Intersection summary written to {args.output}")

if __name__ == "__main__":
    main()
