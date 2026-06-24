# /// script
# requires-python = ">=3.9"
# dependencies = [
#     "matplotlib",
#     "matplotlib-venn",
#     "pandas",
#     "upsetplot"
# ]
# ///

import argparse
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib_venn import venn2, venn3
from upsetplot import plot as upset_plot
from upsetplot import from_contents
import os

def parse_args():
    parser = argparse.ArgumentParser(description="Generate Venn or UpSet diagrams from comparison CSV files.")
    parser.add_argument("input", type=str, help="Path to the input comparison CSV file")
    parser.add_argument("--cols", type=str, nargs="+", help="Specific columns to compare. If not provided, all columns except 'Gene' are used.")
    parser.add_argument("--gene-col", type=str, default="Gene", help="Name of the column containing gene names (default: Gene)")
    parser.add_argument("--type", choices=['venn', 'upset'], default='venn', help="Type of plot to generate: 'venn' (supports 2 or 3 sets) or 'upset' (supports any number of sets)")
    parser.add_argument("--output", "-o", type=str, default="comparison_plot.png", help="Path to save the generated plot")
    return parser.parse_args()

def main():
    args = parse_args()

    if not os.path.exists(args.input):
        print(f"Error: Input file {args.input} not found.")
        return

    # Load dataframe
    sep = "\t" if args.input.lower().endswith(".tsv") else ","
    df = pd.read_csv(args.input, sep=sep)

    if args.gene_col not in df.columns:
        print(f"Error: Gene column '{args.gene_col}' not found in the input file.")
        return

    # Determine columns to compare
    if args.cols:
        cols_to_compare = [col for col in args.cols if col in df.columns]
        missing = [col for col in args.cols if col not in df.columns]
        if missing:
            print(f"Warning: The following requested columns were not found in the file and will be ignored: {missing}")
    else:
        # Exclude typical non-set columns
        cols_to_compare = [col for col in df.columns if col != args.gene_col]
        # Only keep columns that appear to be 0/1 indicator columns
        valid_cols = []
        for col in cols_to_compare:
            unique_vals = set(df[col].dropna().astype(str).unique())
            if unique_vals.issubset({'0', '1', '0.0', '1.0'}):
                valid_cols.append(col)
        
        if not valid_cols:
            print("Could not auto-detect any binary (0/1) comparison columns. Please specify them with --cols.")
            return
        cols_to_compare = valid_cols

    print(f"Columns selected for comparison ({len(cols_to_compare)}):")
    for col in cols_to_compare:
        print(f"  - {col}")

    if len(cols_to_compare) < 2:
        print("Error: At least 2 sets are required to create a Venn diagram.")
        return

    # Force to 3 sets maximum since Venn diagrams only support 2 or 3
    plot_type = args.type
    if len(cols_to_compare) > 3 and plot_type == 'venn':
        print(f"\nNote: Venn diagrams support a maximum of 3 sets.")
        print(f"Automatically trimming the comparison list to the first 3 sets: {cols_to_compare[:3]}")
        cols_to_compare = cols_to_compare[:3]

    # Extract sets
    sets = {}
    for col in cols_to_compare:
        # Select genes where the column value evaluates to '1' or '1.0'
        is_present = df[col].astype(str).isin(['1', '1.0'])
        selected_genes = set(df[is_present][args.gene_col].dropna().astype(str))
        sets[col] = selected_genes
        print(f"Set '{col}' has {len(selected_genes)} genes.")

    plt.figure(figsize=(10, 8))

    if plot_type == 'venn':
        keys = list(sets.keys())
        if len(keys) == 2:
            v = venn2([sets[keys[0]], sets[keys[1]]], set_labels=(keys[0], keys[1]))
        elif len(keys) == 3:
            v = venn3([sets[keys[0]], sets[keys[1]], sets[keys[2]]], set_labels=(keys[0], keys[1], keys[2]))
        plt.title("Venn Diagram of Shared Genes")
        
    elif plot_type == 'upset':
        # UpSetPlot expects a specific format
        contents = {col: list(sets[col]) for col in sets}
        data = from_contents(contents)
        fig = plt.figure(figsize=(12, 8))
        upset_plot(data, fig=fig, show_counts=True)
        plt.suptitle("UpSet Plot of Shared Genes")

    # Clean up filename if user didn't provide one
    output_path = args.output
    if output_path == "comparison_plot.png" and plot_type == 'upset':
        output_path = "comparison_upset.png"
    elif output_path == "comparison_plot.png" and plot_type == 'venn':
        output_path = "comparison_venn.png"

    plt.savefig(output_path, bbox_inches='tight', dpi=300)
    print(f"\nSuccess! Plot saved to {output_path}")

if __name__ == "__main__":
    main()
