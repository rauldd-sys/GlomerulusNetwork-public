"""NORDic / BONESIS startup-time monkey-patches.

Two patches live here:

- patch_bonesis_hyphens(): sanitize gene names returned by the ASP solver.
  pyeda can't parse '-' in variable names, so this rewrites them to '_' at
  the symbol-deserialization layer in bonesis0.

- apply_chunked_string_patch(): replace NORDic's STRING name-mapping with
  a chunked version so large gene sets don't time-out the STRING REST API.
"""

from __future__ import annotations

import logging
from io import StringIO
from time import sleep

import pandas as pd
import requests

_logger = logging.getLogger(__name__)


def patch_bonesis_hyphens() -> None:
    """Rewrite '-' → '_' in gene names returned by the ASP solver.

    pyeda interprets '-' in a variable name as subtraction. This patches
    bonesis0 at the symbol-deserialization layer.
    """
    import bonesis0.asp_encoding as _asp_enc  # type: ignore

    orig = _asp_enc.py_of_symbol

    def _sanitized(symb):
        val = orig(symb)
        return val.replace("-", "_") if isinstance(val, str) else val

    _asp_enc.py_of_symbol = _sanitized


def apply_chunked_string_patch(chunk_size: int = 500) -> None:
    """Replace NORDic's `get_protein_names_from_STRING` with a chunked version.

    Large gene sets (>500 ids) can time-out the STRING REST API in a single
    request. The replacement issues one request per `chunk_size` genes with
    a 1-second sleep between calls and concatenates the responses.
    """
    import NORDic.UTILS.STRING_utils  # type: ignore

    def chunked_get_protein_names_from_STRING(
        gene_list, taxon_id, app_name=None, version="11.5", quiet=False
    ):
        assert app_name
        assert taxon_id
        genes = list(gene_list)
        if not quiet:
            _logger.info("<STRING> Name-mapping genes in chunks")

        output_format = "tsv"
        method = "get_string_ids"
        request_url = "/".join([
            NORDic.UTILS.STRING_utils.string_api_url(version),
            output_format,
            method,
        ])

        res_df_list = []
        for i in range(0, len(genes), chunk_size):
            chunk = genes[i: i + chunk_size]
            params = {
                "identifiers": "\r".join(chunk),
                "species": taxon_id,
                "echo_query": 1,
                "limit": 1,
                "caller_identity": app_name,
            }
            results = requests.post(request_url, data=params).text
            sleep(1)
            try:
                chunk_df = pd.read_csv(StringIO(results), sep="\t")
                if "Error" in chunk_df.columns:
                    _logger.error(
                        f"<STRING> Error: "
                        f"{chunk_df.get('ErrorMessage', 'Unknown')}"
                    )
                    return None
                res_df_list.append(chunk_df)
            except Exception as exc:
                _logger.error(f"<STRING> Failed to parse response: {exc}")
                return None

        if res_df_list:
            res_df = pd.concat(res_df_list, axis=0, ignore_index=True)
        else:
            res_df = pd.DataFrame(
                columns=["queryItem", "stringId", "preferredName", "annotation"]
            )

        for col in ["queryItem", "stringId", "preferredName", "annotation"]:
            if col not in res_df.columns:
                res_df[col] = []

        return res_df[["queryItem", "stringId", "preferredName", "annotation"]]

    NORDic.UTILS.STRING_utils.get_protein_names_from_STRING = (
        chunked_get_protein_names_from_STRING
    )
    _logger.info("Monkey-patched NORDic STRING name-mapping for large gene sets.")
