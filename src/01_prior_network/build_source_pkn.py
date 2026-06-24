"""
add_podocyte_genes_to_pkn.py
============================
Generalisable script that:

  1. Accepts ANY number of gene-list files (CSV / TXT).
  2. Pools all genes into one unique set.
  3. Queries the STRING API via NORDic's get_interactions_from_STRING to
     obtain the full subnetwork for those genes (edges within the gene set
     AND edges to known MetaDEGs partners).
  4. Merges the STRING edges into an existing PKN and saves a new file.

The chunked monkey-patch for NORDic's get_protein_names_from_STRING is
applied automatically so large gene sets never time-out.

Usage – auto-detect paths
--------------------------
    uv run python add_podocyte_genes_to_pkn.py \\
        --genelists ../../data/GenelistPodocytePL_comparisons.csv \\
                    ../../data/pert_readout_uniq_genes.csv

Usage – explicit paths
-----------------------
    uv run python add_podocyte_genes_to_pkn.py \\
        --base-pkn       ../../data/podocyte_data/network_w_pert.tsv \\
        --file-folder    ../../models/podocyte/ \\
        --output         ../../data/podocyte_data/network_pkn_w_podocyte_genesets.tsv \\
        --genelists      ../../data/GenelistPodocytePL_comparisons.csv \\
                         ../../data/pert_readout_uniq_genes.csv
"""

import argparse
import logging
import sys
import time
from contextlib import contextmanager
from io import StringIO
from pathlib import Path
from time import sleep
from typing import List, Optional

import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from glomerulus.patches import apply_chunked_string_patch  # noqa: E402

# ---------------------------------------------------------------------------
# Logging
# ---------------------------------------------------------------------------
logger = logging.getLogger("add_podocyte_genes")
logger.setLevel(logging.INFO)
if not logger.handlers:
    _h = logging.StreamHandler(sys.stdout)
    _h.setFormatter(logging.Formatter("[%(asctime)s] %(message)s", "%H:%M:%S"))
    logger.addHandler(_h)
logger.propagate = False


@contextmanager
def logged_step(label: str):
    start = time.time()
    logger.info(f"START: {label}")
    try:
        yield
    except Exception:
        logger.info(f"FAILED: {label} after {time.time() - start:.1f}s")
        raise
    else:
        logger.info(f"FINISH: {label} in {time.time() - start:.1f}s")


# ---------------------------------------------------------------------------
# Project-root detection
# ---------------------------------------------------------------------------
def detect_project_root(markers=("credentials", "data", "models")) -> Path:
    cwd = Path.cwd()
    for path in [cwd] + list(cwd.parents):
        if all((path / m).exists() for m in markers):
            return path
    raise FileNotFoundError(
        "Could not locate the GlomerulusNetwork project root. "
        "Run from inside the repo or supply explicit --paths."
    )


# ---------------------------------------------------------------------------
# Gene-list loaders
# ---------------------------------------------------------------------------
def load_genelist_file(path: Path) -> set:
    """
    Flexible loader for gene list files:
    - CSV/TSV with a 'Gene' column  → reads that column
    - Single-column text/CSV        → reads first column
    Returns a set of gene symbols.
    """
    try:
        sep = "\t" if path.suffix.lower() == ".tsv" else ","
        df = pd.read_csv(path, sep=sep)
    except Exception:
        df = pd.read_csv(path, header=None)

    # Prefer a column named 'Gene' (case-insensitive)
    gene_col = next(
        (c for c in df.columns if str(c).strip().lower() == "gene"),
        df.columns[0],
    )
    genes = set(df[gene_col].dropna().str.strip().str.strip('"').tolist())
    logger.info(f"  {len(genes):,} genes from {path.name}  (col='{gene_col}')")
    return genes


# ---------------------------------------------------------------------------
# HGNC symbol normalisation
# ---------------------------------------------------------------------------
_HGNC_BASE = "https://rest.genenames.org"
_HGNC_HEADERS = {"Accept": "application/json"}


def _hgnc_fetch(endpoint: str) -> Optional[dict]:
    """GET an HGNC REST endpoint and return the parsed JSON, or None on error."""
    try:
        r = requests.get(f"{_HGNC_BASE}{endpoint}", headers=_HGNC_HEADERS, timeout=10)
        r.raise_for_status()
        data = r.json()
        docs = data.get("response", {}).get("docs", [])
        return docs[0] if docs else None
    except Exception:
        return None


def resolve_hgnc_symbols(gene_set: set) -> dict:
    """
    For every symbol in `gene_set`, check HGNC to see if it is an approved
    symbol or can be resolved via alias_symbol / prev_symbol.

    Returns a dict  {original_symbol: approved_symbol}  for every gene,
    including genes that were already correct (mapped to themselves).
    Genes that could not be resolved at all are kept as-is and warned about.
    """
    mapping = {}          # original → resolved
    unresolved = []       # genes that HGNC couldn't match

    for gene in sorted(gene_set):
        # 1. Try direct approved-symbol fetch
        doc = _hgnc_fetch(f"/fetch/symbol/{gene}")
        if doc and doc.get("status") == "Approved":
            approved = doc["symbol"]
            if approved != gene:
                logger.info(f"  HGNC: {gene!r} → {approved!r} (approved symbol match)")
            mapping[gene] = approved
            sleep(0.1)
            continue

        # 2. Try alias_symbol search
        doc = _hgnc_fetch(f"/search/alias_symbol/{gene}")
        if doc:
            approved = doc["symbol"]
            logger.info(f"  HGNC: {gene!r} → {approved!r} (via alias_symbol)")
            mapping[gene] = approved
            sleep(0.1)
            continue

        # 3. Try prev_symbol search
        doc = _hgnc_fetch(f"/search/prev_symbol/{gene}")
        if doc:
            approved = doc["symbol"]
            logger.info(f"  HGNC: {gene!r} → {approved!r} (via prev_symbol)")
            mapping[gene] = approved
            sleep(0.1)
            continue

        # 4. Give up — keep the original
        logger.warning(f"  HGNC: could not resolve {gene!r} — keeping as-is")
        mapping[gene] = gene
        unresolved.append(gene)
        sleep(0.1)

    return mapping


# ---------------------------------------------------------------------------
# STRING query  (REST API via get_interactions_partners_from_STRING, v11.5)
# ---------------------------------------------------------------------------
def query_string_for_genes(
    gene_set: set,
    file_folder: str,           # kept for signature compat; not used by REST API
    taxon_id: int = 9606,
    version: str = "11.5",
    min_score: float = 0.0,
    app_name: str = "NORDic_PodocyteGenes",
    limit: int = 500,
) -> pd.DataFrame:
    """
    Call NORDic's get_interactions_partners_from_STRING for `gene_set`.

    This hits the STRING REST API directly (no local protein_action file),
    so it works for any STRING version, including v11.5, and finds edges
    for every gene (e.g. SYNPO↔ACTN4/CD2AP/PODXL) regardless of local cache.

    min_score=0.0  → no score threshold (keep all STRING edges).
    limit=500      → return up to 500 partners per gene.

    Returns a DataFrame normalised to columns:
        preferredName_A, preferredName_B, sign, directed, score
    """
    import NORDic.UTILS.STRING_utils

    logger.info(
        f"  Querying STRING REST API for {len(gene_set)} genes "
        f"(version={version}, min_score={min_score}, limit={limit})"
    )
    ppi = NORDic.UTILS.STRING_utils.get_interactions_partners_from_STRING(
        list(gene_set),
        taxon_id,
        min_score=min_score,
        network_type="functional",
        limit=limit,
        app_name=app_name,
        version=version,
    )

    if ppi is None or (hasattr(ppi, '__len__') and len(ppi) == 0):
        logger.warning("  STRING REST API returned no edges.")
        return pd.DataFrame(
            columns=["preferredName_A", "preferredName_B", "sign", "directed", "score"]
        )

    logger.info(f"  STRING returned {len(ppi)} edges")

    # Normalise score column  (REST API may return 'stringdb::score' or 'score')
    if "stringdb::score" in ppi.columns and "score" not in ppi.columns:
        ppi = ppi.rename(columns={"stringdb::score": "score"})
    elif "score" not in ppi.columns:
        ppi["score"] = float("nan")

    # REST API does not return sign/directed – use NORDic defaults
    ppi["sign"]     = 2    # unsigned
    ppi["directed"] = 0    # undirected

    return ppi


# ---------------------------------------------------------------------------
# Edge-key helper
# ---------------------------------------------------------------------------
def make_edge_key(df: pd.DataFrame) -> pd.Series:
    return df.apply(
        lambda r: tuple(sorted([r["preferredName_A"], r["preferredName_B"]])),
        axis=1,
    )


def collapse_duplicates(df: pd.DataFrame) -> pd.DataFrame:
    """Keep the best row per undirected edge pair.

    Primary key = highest score. Tie-break = most informative edge (curated
    sign ±1 and/or directed=1) so a sign=2 / directed=0 STRING-REST bridge
    never overwrites a curated signed/directed edge at equal score. Without
    this tie-break the score-only sort silently downgraded curated edges to
    sign=2/dir=0 during gene-addition (see provenance memory).
    """
    df = df.copy()
    df["_key"] = make_edge_key(df)
    df["_score_sort"] = df["score"].fillna(-1)
    df["_informative"] = (
        df["sign"].isin([1, -1]).astype(int) + (df["directed"] == 1).astype(int)
    )
    df = (
        df
        .sort_values(["_score_sort", "_informative"], ascending=False)
        .drop_duplicates(subset=["_key"], keep="first")
        .drop(columns="_informative")
    )
    return df


# ---------------------------------------------------------------------------
# Main logic
# ---------------------------------------------------------------------------
def build_extended_pkn(
    base_pkn_path: Path,
    genelist_paths: List[Path],
    file_folder: str,
    output_path: Path,
    taxon_id: int = 9606,
    string_version: str = "11.5",
    min_score: float = 0.0,
    anchor_mode: str = "direct",
    extra_genes: Optional[set] = None,
    rename_map: Optional[dict] = None,
) -> None:

    # ------------------------------------------------------------------
    # 1. Load base PKN
    # ------------------------------------------------------------------
    with logged_step("Load base PKN"):
        base_df = pd.read_csv(base_pkn_path, sep="\t")
        base_df.columns = [c.strip() for c in base_df.columns]

        for col in ("preferredName_A", "preferredName_B"):
            if col not in base_df.columns:
                raise ValueError(f"Column '{col}' missing from base PKN: {base_pkn_path}")
        if "sign" not in base_df.columns:
            base_df["sign"] = 2
        if "directed" not in base_df.columns:
            base_df["directed"] = 0
        if "score" not in base_df.columns:
            base_df["score"] = float("nan")

        base_df = base_df[["preferredName_A", "preferredName_B", "sign", "directed", "score"]]
        base_df = collapse_duplicates(base_df)

        base_genes = set(base_df["preferredName_A"]) | set(base_df["preferredName_B"])
        logger.info(f"  {len(base_df):,} edges  |  {len(base_genes):,} unique genes")

    # ------------------------------------------------------------------
    # 3. Pool all input gene lists
    # ------------------------------------------------------------------
    with logged_step("Pool gene lists"):
        new_genes: set = set()
        for p in genelist_paths:
            new_genes |= load_genelist_file(p)
        if extra_genes:
            new_genes |= set(extra_genes)
            logger.info(f"  + {len(extra_genes)} genes from --config")
        logger.info(f"  Combined new gene set: {len(new_genes):,} unique genes")

        already_in_pkn = new_genes & base_genes
        missing_from_pkn = new_genes - base_genes
        logger.info(f"  Already in base PKN : {len(already_in_pkn)}")
        logger.info(f"  Not yet in base PKN : {len(missing_from_pkn)}")

    # ------------------------------------------------------------------
    # 4. Resolve gene symbols to HGNC approved names
    # ------------------------------------------------------------------
    with logged_step("Resolve gene symbols via HGNC"):
        hgnc_map = resolve_hgnc_symbols(new_genes)
        resolved_genes = set(hgnc_map.values())
        remapped = {k: v for k, v in hgnc_map.items() if k != v}
        if remapped:
            logger.info(f"  Remapped {len(remapped)} symbol(s):")
            for orig, canon in sorted(remapped.items()):
                logger.info(f"    {orig!r:20s} → {canon!r}")
        else:
            logger.info("  All symbols are already HGNC-approved.")
        logger.info(f"  Gene set after HGNC resolution: {len(resolved_genes)} genes")
        # Rebuild 'new_genes' with resolved symbols
        new_genes = resolved_genes
        
        # Apply manual gene name overrides before querying STRING.
        # Default = the podocyte override map; --config can supply its own
        # STRING_RENAME_MAP (e.g. PEC needs none).
        effective_rename = (
            rename_map if rename_map is not None
            else {"ARMH4": "C14orf37", "RUBCN": "KIAA0226"}
        )
        new_genes = {effective_rename.get(g, g) for g in new_genes}
        if effective_rename:
            logger.info(f"  Applied {len(effective_rename)} STRING rename override(s): "
                        f"{effective_rename}")
        else:
            logger.info("  No STRING rename overrides")

    # ------------------------------------------------------------------
    # 5. Apply chunked STRING monkey-patch
    # ------------------------------------------------------------------
    apply_chunked_string_patch()

    # ------------------------------------------------------------------
    # 6. Query STRING for the full new-gene set
    # ------------------------------------------------------------------
    with logged_step("Query STRING for new genes"):
        ppi_new = query_string_for_genes(
            gene_set=new_genes,
            file_folder=file_folder,
            taxon_id=taxon_id,
            version=string_version,
            min_score=min_score,
            app_name="NORDic_PodocyteGenesets",
        )

        if ppi_new is None or ppi_new.empty:
            logger.warning("  STRING returned no edges for the new gene set.")
            ppi_new = pd.DataFrame(
                columns=["preferredName_A", "preferredName_B", "sign", "directed", "score"]
            )
        else:
            # Ensure required columns
            for col in ("preferredName_A", "preferredName_B"):
                if col not in ppi_new.columns:
                    raise ValueError(f"STRING output missing column '{col}'")
            if "sign" not in ppi_new.columns:
                ppi_new["sign"] = 2
            if "directed" not in ppi_new.columns:
                ppi_new["directed"] = 0
            if "score" not in ppi_new.columns:
                ppi_new["score"] = float("nan")

            ppi_new = ppi_new[
                ["preferredName_A", "preferredName_B", "sign", "directed", "score"]
            ].copy()

            # Filter:
            #  (a) At least one node must be a new query gene.
            #  (b) Neither node is a miRNA (hsa-mir-*, etc.)
            def _is_mirna(sym: str) -> bool:
                s = str(sym).lower()
                return s.startswith("hsa-mir") or s.startswith("hsa-let") or "mirna" in s

            mask_a_new = ppi_new["preferredName_A"].isin(new_genes)
            mask_b_new = ppi_new["preferredName_B"].isin(new_genes)
            mask_a_ok  = ~ppi_new["preferredName_A"].apply(_is_mirna)
            mask_b_ok  = ~ppi_new["preferredName_B"].apply(_is_mirna)

            ppi_new = ppi_new[
                (mask_a_new | mask_b_new) & mask_a_ok & mask_b_ok
            ].copy()
            logger.info(f"  Edges after miRNA-exclusion filter: {len(ppi_new):,}")

            # ---- Anchor-to-PKN filter ----
            # In 'direct' mode, keep only edges where BOTH endpoints belong
            # to our known gene universe (base PKN genes ∪ query genes).
            # This prevents "hitchhiker" genes (random STRING interaction
            # partners that are neither in the PKN nor in our gene lists)
            # from inflating the model.
            if anchor_mode == "direct":
                before_anchor = len(ppi_new)
                allowed_genes = base_genes | new_genes
                mask_a_allowed = ppi_new["preferredName_A"].isin(allowed_genes)
                mask_b_allowed = ppi_new["preferredName_B"].isin(allowed_genes)
                ppi_new = ppi_new[mask_a_allowed & mask_b_allowed].copy()
                dropped = before_anchor - len(ppi_new)
                logger.info(
                    f"  Anchor-to-PKN filter (mode={anchor_mode!r}): "
                    f"kept {len(ppi_new):,}, dropped {dropped:,} edges "
                    f"with hitchhiker endpoints"
                )
            else:
                logger.info(f"  Anchor-to-PKN filter: disabled (mode={anchor_mode!r})")

    # ------------------------------------------------------------------
    # 7. Merge base PKN + STRING edges, deduplicate
    # ------------------------------------------------------------------
    with logged_step("Merge and deduplicate"):
        combined = pd.concat([base_df, ppi_new], axis=0, ignore_index=True)
        before = len(combined)
        combined = collapse_duplicates(combined)
        removed = before - len(combined)

        truly_new_mask = ~combined["_key"].isin(base_df["_key"])
        n_added = truly_new_mask.sum()

        logger.info(f"  Edges before dedup  : {before:,}")
        logger.info(f"  Duplicates removed  : {removed:,}")
        logger.info(f"  Edges added to PKN  : {n_added:,}")
        logger.info(f"  Total output edges  : {len(combined):,}")

        combined = combined.drop(columns=["_key", "_score_sort"])

    # ------------------------------------------------------------------
    # 8. Sanity checks
    # ------------------------------------------------------------------
    out_genes = set(combined["preferredName_A"]) | set(combined["preferredName_B"])
    mirna_leak = {g for g in out_genes if "mir" in g.lower()}
    if mirna_leak:
        logger.warning(f"  ⚠  miRNA-like nodes in output ({len(mirna_leak)}): {sorted(mirna_leak)[:5]}…")
    else:
        logger.info("  ✓ No miRNA nodes in output")

    missing_still = new_genes - out_genes
    if missing_still:
        logger.warning(
            f"  ⚠  {len(missing_still)} new-list genes could not be found in STRING "
            f"or connected to the network: {sorted(missing_still)}"
        )
    else:
        logger.info("  ✓ All new-list genes appear in the output network")

    # ------------------------------------------------------------------
    # 9. Save
    # ------------------------------------------------------------------
    with logged_step("Save output"):
        output_path.parent.mkdir(parents=True, exist_ok=True)
        combined.to_csv(output_path, sep="\t", index=False)
        logger.info(f"  → {output_path}")

    # ------------------------------------------------------------------
    # Summary
    # ------------------------------------------------------------------
    print("\n" + "=" * 65)
    print("SUMMARY")
    print("=" * 65)
    print(f"  Gene list files               : {len(genelist_paths)}")
    for p in genelist_paths:
        print(f"    {p.name}")
    print(f"  Combined new genes            : {len(new_genes)}")
    print(f"  Already in base PKN           : {len(already_in_pkn)}")
    print(f"  Newly introduced to PKN       : {len(new_genes - out_genes ^ missing_still - missing_still):,}"
          f"  (not found in STRING: {len(missing_still)})")
    print(f"  Base PKN edges                : {len(base_df):,}")
    print(f"  STRING edges for new genes    : {len(ppi_new):,}")
    print(f"  Net new edges added           : {n_added:,}")
    print(f"  TOTAL edges in output         : {len(combined):,}")
    print(f"  Output file                   : {output_path}")
    print("=" * 65)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(
        description=(
            "Pool genes from N gene-list files, query STRING via NORDic, "
            "and merge the resulting interactions into an existing PKN."
        )
    )
    parser.add_argument(
        "--genelists",
        nargs="+",
        type=Path,
        default=None,
        metavar="PATH",
        help="One or more gene-list files (CSV/TSV/TXT). "
             "Defaults to the two standard podocyte gene lists.",
    )
    parser.add_argument("--config", type=str, default=None,
                        help="Cell-type config module (e.g. 'pec' or "
                             "'glomerulus.configs.pec'). When given, PERTURBED_GENES "
                             "+ READOUT_GENES (and optional STRING_RENAME_MAP) are read "
                             "from it and added to the new-gene set.")
    parser.add_argument("--base-pkn",       type=Path, default=None,
                        help="Existing PKN TSV to extend.")
    parser.add_argument("--file-folder",    type=str,  default=None,
                        help="NORDic file-folder for STRING cache.")
    parser.add_argument("--output",         type=Path, default=None,
                        help="Output TSV path.")
    parser.add_argument("--taxon-id",       type=int,  default=9606,
                        help="NCBI taxon ID (default: 9606 = Homo sapiens).")
    parser.add_argument("--string-version", type=str,  default="11.5",
                        help="STRING DB version (default: 11.5).")
    parser.add_argument("--min-score",      type=float, default=0.0,
                        help="Minimum STRING combined score (default: 0.0 = no filter).")
    parser.add_argument(
        "--anchor-to-pkn",
        type=str,
        choices=["direct", "none"],
        default="direct",
        help=(
            "Edge anchoring strategy. "
            "'direct': keep only STRING edges where at least one endpoint "
            "already exists in the base PKN (prevents hitchhiker genes). "
            "'none': keep all STRING edges (original behavior). "
            "Default: 'direct'."
        ),
    )
    args = parser.parse_args()

    # --- auto-detect project root ----------------------------------------
    root = detect_project_root()
    logger.info(f"Project root: {root}")

    # --- optional cell-type config ---------------------------------------
    extra_genes: Optional[set] = None
    rename_map: Optional[dict] = None
    if args.config:
        import importlib
        sys.path.insert(0, str(root / "src"))
        mod_name = (args.config if "." in args.config
                    else f"glomerulus.configs.{args.config}")
        cfg_mod = importlib.import_module(mod_name)
        extra_genes = set(getattr(cfg_mod, "PERTURBED_GENES", [])) | set(
            getattr(cfg_mod, "READOUT_GENES", [])
        )
        rename_map = getattr(cfg_mod, "STRING_RENAME_MAP", None)
        logger.info(f"Config '{mod_name}': {len(extra_genes)} perturbed+readout genes "
                    f"({sorted(extra_genes)})")

    base_pkn = args.base_pkn or (
        root / "data" / "podocyte_data" / "network_w_pert.tsv"
    )
    file_folder = args.file_folder or str(root / "models" / "podocyte") + "/"
    output = args.output or (
        root / "data" / "podocyte_data" / "network_pkn_w_podocyte_genesets.tsv"
    )
    # Genelists default to the podocyte lists only when neither --genelists
    # nor --config is provided (so a config-driven run needs no gene files).
    if args.genelists is not None:
        genelist_paths: List[Path] = args.genelists
    elif args.config:
        genelist_paths = []
    else:
        genelist_paths = [
            root / "data" / "GenelistPodocytePL_comparisons.csv",
            root / "data" / "pert_readout_uniq_genes.csv",
        ]

    # --- validate -----------------------------------------------------------
    if not base_pkn.exists():
        logger.error(f"File not found (base PKN): {base_pkn}")
        sys.exit(1)

    for p in genelist_paths:
        if not p.exists():
            logger.error(f"Gene-list file not found: {p}")
            sys.exit(1)

    # --- ensure file_folder exists ------------------------------------------
    Path(file_folder).mkdir(parents=True, exist_ok=True)

    build_extended_pkn(
        base_pkn_path=base_pkn,
        genelist_paths=genelist_paths,
        file_folder=file_folder,
        output_path=output,
        taxon_id=args.taxon_id,
        string_version=args.string_version,
        min_score=args.min_score,
        anchor_mode=args.anchor_to_pkn,
        extra_genes=extra_genes,
        rename_map=rename_map,
    )


if __name__ == "__main__":
    main()
