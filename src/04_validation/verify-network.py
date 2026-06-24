import argparse
import pandas as pd
import os


def parse_args():
    parser = argparse.ArgumentParser(
        description="Check the presence of a list of genes across multiple files."
    )
    parser.add_argument(
        "genelist", type=str, help="Path to the main genelist file (reference list)"
    )
    parser.add_argument(
        "genesets",
        type=str,
        nargs="+",
        help="Paths to the geneset files to check against (can be .csv, .txt, .tsv, etc.)",
    )
    parser.add_argument(
        "--output",
        "-o",
        type=str,
        default="gene_presence.csv",
        help="Output CSV file path (default: gene_presence.csv)",
    )
    parser.add_argument(
        "--col",
        type=str,
        default="0",
        help="Column index (0-based) or name to read from the genesets (default: 0)",
    )
    parser.add_argument(
        "--genelist-col",
        type=str,
        default="0",
        help="Column index (0-based) or name for the main genelist (default: 0)",
    )
    parser.add_argument(
        "--has-header",
        action="store_true",
        help="Add this flag if the input files contain a header row",
    )
    parser.add_argument(
        "--keep-all",
        action="store_true",
        help="Keep all columns of the original reference file and append 'presence_[file]'",
    )
    return parser.parse_args()


def load_gene_set(filepath, col, has_header):
    """
    Loads a file and extracts a specific column as a set of genes.
    """
    header = 0 if has_header else None

    # Try reading as csv or tsv depending on extension
    sep = "," if filepath.lower().endswith(".csv") else "\t"

    try:
        # First attempt with standard separators
        df = pd.read_csv(filepath, sep=sep, header=header, dtype=str)
    except Exception:
        # Fallback to whitespace delimiter for generic text files
        df = pd.read_csv(filepath, sep=r'\s+', header=header, dtype=str)

    # Determine which column to extract
    if col.isdigit():
        col_idx = int(col)
        if col_idx < len(df.columns):
            genes = df.iloc[:, col_idx]
        else:
            raise ValueError(f"Column index {col_idx} out of bounds for {filepath}")
    else:
        if col in df.columns:
            genes = df[col]
        else:
            raise ValueError(f"Column name '{col}' not found in {filepath}")

    # Clean the gene names (drop NAs, stringify, strip whitespace)
    cleaned_genes = set(genes.dropna().astype(str).str.strip())
    return cleaned_genes


def main():
    args = parse_args()

    print(f"Loading main genelist from {args.genelist}...")
    try:
        if args.keep_all:
            header = 0 if args.has_header else None
            sep = "," if args.genelist.lower().endswith(".csv") else "\t"
            try:
                base_df = pd.read_csv(args.genelist, sep=sep, header=header, dtype=str)
            except Exception:
                base_df = pd.read_csv(args.genelist, sep=r'\s+', header=header, dtype=str)

            if args.genelist_col.isdigit():
                col_idx = int(args.genelist_col)
                ref_col = base_df.columns[col_idx]
            else:
                ref_col = args.genelist_col
                
            main_genes = base_df[ref_col].astype(str).str.strip().tolist()
        else:
            main_genes_set = load_gene_set(
                args.genelist, args.genelist_col, args.has_header
            )
            # Keep original order, or just sort them
            main_genes = sorted(list(main_genes_set))
            base_df = pd.DataFrame({"Gene": main_genes})
            
    except Exception as e:
        print(f"Error loading main genelist: {e}")
        return

    print(f"Found {len(main_genes)} rows/genes in the reference list.")

    # Process each comparative geneset
    for geneset_file in args.genesets:
        print(f"Checking against {geneset_file}...")
        try:
            geneset = load_gene_set(geneset_file, args.col, args.has_header)
            filename = os.path.basename(geneset_file)

            # Create a binary presence/absence list (1 if present, 0 if not)
            presence = [1 if str(gene).strip() in geneset and str(gene).strip() != 'nan' else 0 for gene in main_genes]

            # Handle potential duplicate filenames by appending a suffix if needed
            col_name = f"presence_{filename}" if args.keep_all else filename
            counter = 1
            original_col_name = col_name
            while col_name in base_df.columns:
                col_name = f"{original_col_name}_{counter}"
                counter += 1

            base_df[col_name] = presence

        except Exception as e:
            print(f"Error processing {geneset_file}: {e}")

    # Compile the final dataframe and output to CSV
    base_df.to_csv(args.output, index=False)
    print(f"\nSuccess! Results written to {args.output}")


if __name__ == "__main__":
    main()
