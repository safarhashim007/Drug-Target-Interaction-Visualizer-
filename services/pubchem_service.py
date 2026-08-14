"""
PubChem PUG REST API service.

Handles all external HTTP communication with the NCBI PubChem database,
including compound resolution by name/SMILES, CID lookup, 3D SDF fetching,
and compound name resolution.

Features:
- Connection pooling & HTTP retries with exponential backoff
- In-memory TTL response caching to minimize redundant outbound network traffic
- Configurable timeout and SSL verification settings
"""

import threading
from typing import Any, Dict, Optional, cast
from urllib.parse import quote

import requests as http_client
from requests.adapters import HTTPAdapter
from urllib3.util import Retry

from config import Config
from repository.cache_repository import global_cache
from utils.exceptions import InvalidCompoundError, PubChemUnavailableError
from utils.logger import get_logger, log_structured
from utils.profiler import profile_function

logger = get_logger(__name__)


_global_session: Optional[http_client.Session] = None
_session_lock = threading.Lock()


def _get_session() -> http_client.Session:
    """
    Return a shared singleton requests.Session with connection pooling and retries.

    Implements:
    - HTTP connection pooling
    - Retry strategy with exponential backoff for transient server errors (500, 502, 503, 504)
    - Configurable User-Agent and SSL verification settings
    """
    global _global_session
    if _global_session is not None:
        return _global_session

    with _session_lock:
        if _global_session is None:
            session = http_client.Session()
            session.headers.update({"User-Agent": Config.USER_AGENT})
            session.verify = Config.SSL_VERIFY

            retry_strategy = Retry(
                total=Config.HTTP_MAX_RETRIES,
                backoff_factor=Config.HTTP_BACKOFF_FACTOR,
                status_forcelist=[500, 502, 503, 504],
                raise_on_status=False,
            )

            adapter = HTTPAdapter(
                pool_connections=Config.HTTP_POOL_CONNECTIONS,
                pool_maxsize=Config.HTTP_POOL_MAXSIZE,
                max_retries=retry_strategy,
            )

            session.mount("https://", adapter)
            session.mount("http://", adapter)
            _global_session = session

        return _global_session


@profile_function(operation="lookup_compound", is_pubchem=True)
def lookup_compound(query: str) -> Dict[str, Any]:
    """
    Resolve a compound by name or SMILES string via PubChem PUG REST.

    Uses a namespace heuristic: if query contains SMILES structural characters (=#[]()@),
    try 'smiles' namespace first, otherwise 'name'. Caches successful lookups.

    Args:
        query: Compound name or SMILES string.

    Returns:
        Dict containing name, smiles, cid, mw, logp, tpsa, hbd, hba, rot.

    Raises:
        InvalidCompoundError: If compound is not found in PubChem (404).
        PubChemUnavailableError: If PubChem API is unreachable or returns error.
    """
    cleaned_query = query.strip()
    cache_key = f"compound:{cleaned_query.lower()}"

    cached = global_cache.get(cache_key)
    if cached is not None:
        log_structured(logger, 10, "Cache hit for PubChem compound lookup", query=cleaned_query)
        return cast(Dict[str, Any], cached)

    session = _get_session()
    encoded = quote(cleaned_query)

    if any(c in "=#[]()@" for c in cleaned_query):
        namespaces = ["smiles", "name"]
    else:
        namespaces = ["name", "smiles"]

    properties = (
        "Title,CanonicalSMILES,IsomericSMILES,MolecularFormula,MolecularWeight,"
        "XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount"
    )

    data: Optional[Dict[str, Any]] = None
    used_namespace: str = ""

    for ns in namespaces:
        props_url = f"{Config.PUBCHEM_BASE_URL}/{ns}/{encoded}/property/{properties}/JSON"
        try:
            resp = session.get(props_url, timeout=Config.PUBCHEM_TIMEOUT)
            if resp.status_code == 404:
                log_structured(
                    logger, 10, "PubChem namespace 404", namespace=ns, query=cleaned_query
                )
                continue
            resp.raise_for_status()
            data = resp.json()
            used_namespace = ns
            break
        except http_client.exceptions.HTTPError as e:
            if e.response is not None and e.response.status_code == 404:
                continue
            log_structured(
                logger, 40, "PubChem HTTP error", query=cleaned_query, namespace=ns, error=str(e)
            )
            raise PubChemUnavailableError(f"PubChem lookup failed: {e}") from e
        except http_client.exceptions.RequestException as e:
            log_structured(
                logger, 40, "PubChem connection error", query=cleaned_query, error=str(e)
            )
            raise PubChemUnavailableError(f"PubChem lookup failed: {e}") from e

    if not data or "PropertyTable" not in data or "Properties" not in data["PropertyTable"]:
        log_structured(logger, 20, "Compound not found in PubChem", query=cleaned_query)
        raise InvalidCompoundError(cleaned_query)

    props = data["PropertyTable"]["Properties"][0]
    smiles = (
        props.get("CanonicalSMILES")
        or props.get("IsomericSMILES")
        or props.get("ConnectivitySMILES")
        or ""
    )

    if not smiles and used_namespace == "smiles":
        smiles = cleaned_query

    if not smiles:
        log_structured(logger, 30, "No SMILES found for compound", query=cleaned_query)
        raise InvalidCompoundError(cleaned_query)

    cid = _fetch_cid(session, used_namespace, encoded)

    result: Dict[str, Any] = {
        "name": props.get("Title", cleaned_query),
        "smiles": smiles,
        "cid": cid,
        "formula": props.get("MolecularFormula"),
        "mw": props.get("MolecularWeight"),
        "logp": props.get("XLogP"),
        "tpsa": props.get("TPSA"),
        "hbd": props.get("HBondDonorCount"),
        "hba": props.get("HBondAcceptorCount"),
        "rot": props.get("RotatableBondCount"),
    }

    global_cache.set(cache_key, result)
    log_structured(
        logger,
        20,
        "Resolved compound from PubChem",
        query=cleaned_query,
        smiles=smiles[:40],
        cid=cid,
    )
    return result


def _fetch_cid(session: http_client.Session, namespace: str, encoded_query: str) -> Optional[int]:
    """Fetch PubChem Compound ID (CID) for a resolved compound."""
    cid_url = f"{Config.PUBCHEM_BASE_URL}/{namespace}/{encoded_query}/cids/JSON"
    try:
        resp = session.get(cid_url, timeout=Config.PUBCHEM_TIMEOUT)
        resp.raise_for_status()
        cid_data = resp.json()
        return int(cid_data["IdentifierList"]["CID"][0])
    except Exception as e:
        log_structured(
            logger, 10, "CID fetch non-critical failure", query=encoded_query, error=str(e)
        )
        return None


@profile_function(operation="fetch_3d_sdf", is_pubchem=True)
def fetch_3d_sdf(cid: str) -> str:
    """
    Fetch 3D SDF conformer from PubChem by CID.

    Args:
        cid: PubChem Compound Identifier.

    Returns:
        Raw SDF text string.

    Raises:
        InvalidCompoundError: If 3D SDF is not available for this CID.
        PubChemUnavailableError: If PubChem API is unreachable.
    """
    cache_key = f"sdf:{cid}"
    cached_sdf = global_cache.get(cache_key)
    if cached_sdf is not None and isinstance(cached_sdf, str):
        log_structured(logger, 10, "Cache hit for 3D SDF", cid=cid)
        return cached_sdf

    session = _get_session()
    url = f"{Config.PUBCHEM_BASE_URL}/cid/{cid}/record/SDF/?record_type=3d"

    try:
        resp = session.get(url, timeout=Config.PUBCHEM_SDF_TIMEOUT)
        if resp.status_code == 404:
            log_structured(logger, 20, "3D SDF not available for CID", cid=cid)
            raise InvalidCompoundError(f"3D SDF not available for CID {cid}")
        resp.raise_for_status()
        sdf_text = resp.text
        global_cache.set(cache_key, sdf_text)
        log_structured(
            logger, 20, "Fetched 3D SDF from PubChem", cid=cid, length_bytes=len(sdf_text)
        )
        return sdf_text
    except InvalidCompoundError:
        raise
    except http_client.exceptions.RequestException as e:
        log_structured(logger, 40, "3D SDF fetch failed", cid=cid, error=str(e))
        raise PubChemUnavailableError(f"SDF fetch failed: {e}") from e


def get_compound_name(smiles: str, mol: Any) -> str:
    """
    Resolve a human-readable compound name from SMILES.

    Args:
        smiles: SMILES representation.
        mol: RDKit Mol object (for formula fallback).

    Returns:
        Human-readable compound title string.
    """
    try:
        session = _get_session()
        encoded = quote(smiles)
        url = f"{Config.PUBCHEM_BASE_URL}/smiles/{encoded}/property/Title/JSON"
        resp = session.get(url, timeout=Config.PUBCHEM_NAME_TIMEOUT)
        resp.raise_for_status()
        data = resp.json()
        title = str(data["PropertyTable"]["Properties"][0]["Title"])
        log_structured(logger, 10, "PubChem resolved title for SMILES", title=title)
        return title
    except Exception as e:
        log_structured(logger, 10, "PubChem title lookup fallback", error=str(e))

    try:
        from rdkit.Chem.rdMolDescriptors import CalcMolFormula  # type: ignore

        formula = str(CalcMolFormula(mol))
        return f"Compound ({formula})"
    except Exception:
        return "Custom Compound"
