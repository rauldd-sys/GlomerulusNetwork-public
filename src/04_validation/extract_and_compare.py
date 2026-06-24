import pandas as pd
import re
import os
import subprocess

def extract_genes(input_file, output_file):
    print(f"Reading data from {input_file}...")
    df = pd.read_csv(input_file, sep='\t')
    
    unique_genes = set()
    for col in ['Perturbed', 'Readouts']:
        for val in df[col].dropna():
            # Find all strings before a colon in the dictionary representation
            genes = re.findall(r'["\']([^"\']+)["\']\s*:', str(val))
            unique_genes.update(genes)
    
    unique_genes = sorted(list(unique_genes))
    print(f"Extracted {len(unique_genes)} unique genes from Perturbed and Readouts columns.")
    
    pd.DataFrame({'Gene': unique_genes}).to_csv(output_file, index=False)
    print(f"Saved unique genes to {output_file}")
    return output_file

def main():
    base_dir = "/Users/raulduran/Documents/M2_GENIOMHE/stage_IBENS/GlomerulusNetwork"
    input_tsv = os.path.join(base_dir, "data", "Pert_genes_val.tsv")
    extracted_csv = os.path.join(base_dir, "data", "pert_readout_uniq_genes.csv")
    comparisons_csv = os.path.join(base_dir, "data", "MalageneFSGS_comparisons.csv")
    verify_script = os.path.join(base_dir, "src", "04_validation", "verify-network.py")
    
    # 1. Extract the genes
    extract_genes(input_tsv, extracted_csv)
    
    # 2. Compare using verify-network.py against MalageneFSGS_comparisons.csv
    # We will use MalageneFSGS_comparisons.csv as the base reference to append a new column.
    import sys
    print(f"\nRunning verify-network.py to compare against {comparisons_csv}...")
    cmd = [
        sys.executable, verify_script,
        comparisons_csv,
        extracted_csv,
        "--keep-all",
        "--has-header",
        "--output", comparisons_csv  # Overwrite or write to a new file, let's overwrite to keep it simple as requested
    ]
    
    subprocess.run(cmd, check=True)
    print("\nDone! Pipeline finished successfully.")

if __name__ == "__main__":
    main()
