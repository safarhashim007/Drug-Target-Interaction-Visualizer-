"""
API route definitions.

All Flask endpoints are defined here as a Blueprint. Routes are thin
controllers: validate input → call service → return JSON response.

The blueprint is registered at /api/v1 and /api (for backward compatibility).
"""

import base64
import secrets
import time
from datetime import datetime, timezone
from typing import Any, Dict, Union

from flask import Blueprint, Response, current_app, jsonify, request, session

from api.security import authenticated, csrf_token
from api.validation import (
    validate_cid,
    validate_payload_size,
    validate_search_query,
    validate_smiles,
)
from config import Config
from services import (
    descriptor_service,
    graph_service,
    interaction_service,
    pubchem_service,
    simulation_service,
    visualization_service,
)
from services.passkey_service import PasskeyError, PasskeyService
from utils.exceptions import InvalidSmilesError, ValidationError
from utils.logger import get_logger, log_structured

logger = get_logger(__name__)

# Track application start time for uptime calculation
START_TIME: float = time.time()

api_bp = Blueprint("api", __name__)


def _passkey_service() -> PasskeyService:
    return current_app.extensions["passkey_service"]


def _require_authenticated_user() -> str:
    user_name = session.get("auth_user")
    if not user_name:
        raise PasskeyError("Sign in with your password before managing passkeys.")
    return str(user_name)


def _new_challenge(purpose: str) -> bytes:
    challenge = secrets.token_bytes(32)
    session[f"webauthn_{purpose}_challenge"] = base64.urlsafe_b64encode(challenge).decode("ascii")
    return challenge


def _consume_challenge(purpose: str) -> bytes:
    encoded = session.pop(f"webauthn_{purpose}_challenge", None)
    if not encoded:
        raise PasskeyError("This passkey request expired. Please try again.")
    return base64.urlsafe_b64decode(encoded)


def _request_rp_id() -> str:
    return str(current_app.config["WEBAUTHN_RP_ID"])


def _request_origin() -> str:
    return (
        request.headers.get("Origin") or current_app.config["PUBLIC_BASE_URL"] or request.host_url
    ).rstrip("/")


@api_bp.route("/auth/session")
def session_status() -> Any:
    """Bootstrap CSRF and check the actual server-side authentication state."""
    response = jsonify(
        {
            "authenticated": authenticated(),
            "csrf_token": csrf_token(),
            "demo_mode": current_app.config["DEMO_MODE"],
            "passkeys_enabled": current_app.config["PASSKEYS_ENABLED"],
        }
    )
    response.headers["Cache-Control"] = "no-store"
    return response


@api_bp.route("/auth/login", methods=["POST"])
def password_login() -> Any:
    """Create the existing authenticated session after password verification."""
    payload = request.get_json(silent=True) or {}
    username = str(payload.get("username", "")).strip()
    password = str(payload.get("password", ""))
    if not secrets.compare_digest(
        username, current_app.config["AUTH_DEMO_USERNAME"]
    ) or not secrets.compare_digest(password, current_app.config["AUTH_DEMO_PASSWORD"]):
        return jsonify({"error": "Invalid credentials."}), 401
    session.clear()
    session["auth_user"] = username
    return jsonify({"authenticated": True, "user": username, "csrf_token": csrf_token()})


@api_bp.route("/auth/logout", methods=["POST"])
def logout() -> Any:
    session.clear()
    return jsonify({"authenticated": False})


@api_bp.route("/auth/passkeys/status")
def passkey_status() -> Any:
    """Return status of the single authorized Master Fingerprint."""
    try:
        _require_authenticated_user()
    except PasskeyError as error:
        return jsonify({"error": str(error)}), 401
    return jsonify(_passkey_service().get_master_status())


@api_bp.route("/auth/passkeys/registration/options", methods=["POST"])
def passkey_registration_options() -> Any:
    try:
        user_name = _require_authenticated_user()
        return jsonify(
            _passkey_service().registration_options(
                user_name, _new_challenge("registration"), _request_rp_id()
            )
        )
    except PasskeyError as error:
        return jsonify({"error": str(error)}), 400


@api_bp.route("/auth/passkeys/registration/verify", methods=["POST"])
def passkey_registration_verify() -> Any:
    try:
        user_name = _require_authenticated_user()
        payload = request.get_json(silent=True) or {}
        credential = payload.get("credential") if "credential" in payload else payload
        person_name = payload.get("person_name") or "Primary Researcher (Master Key)"

        if not isinstance(credential, dict):
            raise PasskeyError("Passkey enrollment response is missing.")

        result = _passkey_service().verify_registration(
            user_name,
            credential,
            _consume_challenge("registration"),
            _request_origin(),
            _request_rp_id(),
            person_name=person_name,
        )
        return jsonify(
            {
                "enrolled": True,
                "person_name": result["person_name"],
            }
        )
    except PasskeyError as error:
        return jsonify({"error": str(error)}), 400
    except Exception:
        logger.exception("Passkey enrollment verification failed")
        return jsonify({"error": "Could not verify this passkey. Please try again."}), 400


@api_bp.route("/auth/passkeys/delete", methods=["POST"])
def passkey_delete() -> Any:
    """Delete the registered master passkey."""
    try:
        _require_authenticated_user()
        _passkey_service().delete_passkey()
        return jsonify({"success": True, "enrolled": False})
    except PasskeyError as error:
        return jsonify({"error": str(error)}), 400
    except Exception:
        logger.exception("Passkey deletion failed")
        return jsonify({"error": "Failed to revoke master fingerprint."}), 400


@api_bp.route("/auth/passkeys/authentication/options", methods=["POST"])
def passkey_authentication_options() -> Any:
    return jsonify(
        _passkey_service().authentication_options(
            _new_challenge("authentication"), _request_rp_id()
        )
    )


@api_bp.route("/auth/passkeys/authentication/verify", methods=["POST"])
def passkey_authentication_verify() -> Any:
    try:
        credential = request.get_json(silent=True)
        if not isinstance(credential, dict):
            raise PasskeyError("Passkey authentication response is missing.")
        result = _passkey_service().verify_authentication(
            credential,
            _consume_challenge("authentication"),
            _request_origin(),
            _request_rp_id(),
        )
        session.clear()
        session["auth_user"] = result["user_name"]
        return jsonify(
            {
                "authenticated": True,
                "user": result["user_name"],
                "person_name": result["person_name"],
                "csrf_token": csrf_token(),
            }
        )
    except PasskeyError as error:
        return jsonify({"error": str(error)}), 401
    except Exception:
        logger.exception("Passkey authentication verification failed")
        return (
            jsonify({"error": "Could not verify this passkey. Please sign in with your password."}),
            401,
        )


@api_bp.route("/health")
def health_check() -> Any:
    """
    Application health status endpoint.
    ---
    tags:
      - System
    responses:
      200:
        description: System operational health status
        schema:
          type: object
          properties:
            status:
              type: string
              example: healthy
            version:
              type: string
              example: 2.3.0
            timestamp:
              type: string
            uptime_seconds:
              type: number
    """
    uptime_seconds = round(time.time() - START_TIME, 2)
    timestamp = datetime.now(timezone.utc).isoformat()

    response_data: Dict[str, Union[str, float]] = {
        "status": "healthy",
        "version": Config.VERSION,
        "timestamp": timestamp,
        "uptime": f"{uptime_seconds}s",
        "uptime_seconds": uptime_seconds,
    }
    return jsonify(response_data), 200


@api_bp.route("/version")
def version_info() -> Any:
    """
    Application version information endpoint.
    ---
    tags:
      - System
    responses:
      200:
        description: Active version and API canonical prefix
        schema:
          type: object
          properties:
            version:
              type: string
              example: 2.3.0
            api:
              type: string
              example: v1
    """
    return (
        jsonify(
            {
                "version": Config.VERSION,
                "api": Config.API_PREFIX,
            }
        ),
        200,
    )


@api_bp.route("/compound")
def get_compound() -> Any:
    """
    Proxy PubChem compound lookup by name or SMILES.
    ---
    tags:
      - Compound
    parameters:
      - name: query
        in: query
        type: string
        required: true
        description: Drug title (e.g. Aspirin) or SMILES string
    responses:
      200:
        description: Resolved PubChem compound data
      400:
        description: Invalid or missing query parameter
      404:
        description: Compound not found in PubChem
      502:
        description: PubChem API service error
    """
    raw_query = request.args.get("query") or request.args.get("q") or ""
    query = validate_search_query(raw_query)
    result = pubchem_service.lookup_compound(query)
    log_structured(logger, 20, "Compound query resolved", endpoint="/compound", query=query)
    return jsonify(result)


@api_bp.route("/sdf")
def get_sdf() -> Any:
    """
    Proxy PubChem 3D SDF fetch by CID.
    ---
    tags:
      - Visualization
    parameters:
      - name: cid
        in: query
        type: string
        required: true
        description: PubChem Compound ID (e.g. 2244)
    responses:
      200:
        description: Raw V2000/V3000 3D SDF text
      400:
        description: Invalid or non-numeric CID
      404:
        description: 3D SDF structure unavailable
    """
    cid = validate_cid(request.args.get("cid", ""))
    sdf_text = pubchem_service.fetch_3d_sdf(cid)
    log_structured(logger, 20, "3D SDF retrieved", endpoint="/sdf", cid=cid)
    return Response(sdf_text, mimetype="text/plain")


@api_bp.route("/analyze", methods=["POST"])
def analyze() -> Any:
    """
    Run local RDKit molecular property calculation and target interaction inference.
    Accepts SMILES or compound name.
    ---
    tags:
        - Analysis
    parameters:
        - in: body
          name: body
          required: true
          schema:
            type: object
            required:
              - smiles
            properties:
              smiles:
                type: string
                example: CC(=O)OC1=CC=CC=C1C(=O)O
    responses:
        200:
          description: Complete chemical property descriptors and predicted target interactions
        400:
          description: Invalid or unparseable SMILES string or compound name
    """
    validate_payload_size(request.content_length)

    data = request.get_json(silent=True) or {}
    smiles_or_name = data.get("smiles", "").strip()
    if not smiles_or_name:
        raise ValidationError("No compound input (SMILES or Name) provided")

    if len(smiles_or_name) > Config.MAX_SMILES_LENGTH:
        raise ValidationError(f"Input too long (max {Config.MAX_SMILES_LENGTH} characters)")

    mol = None
    canonical_smiles = smiles_or_name
    pubchem_data = None

    try:
        mol = descriptor_service.parse_smiles(smiles_or_name)
    except InvalidSmilesError:
        # Not a valid SMILES, try resolving as name via PubChem
        try:
            pubchem_data = pubchem_service.lookup_compound(smiles_or_name)
            canonical_smiles = pubchem_data["smiles"]
            mol = descriptor_service.parse_smiles(canonical_smiles)
        except Exception:
            raise ValidationError(
                f"Could not resolve compound input '{smiles_or_name}'. "
                "Please enter a valid compound name or SMILES."
            ) from None

    descriptors = descriptor_service.calculate_descriptors(mol)
    targets = interaction_service.detect_interactions(mol)
    svg2d = visualization_service.generate_2d_svg(mol)
    mblock = visualization_service.generate_3d_molblock(mol)

    if pubchem_data:
        compound_name = pubchem_data.get("name", smiles_or_name)
    else:
        compound_name = pubchem_service.get_compound_name(canonical_smiles, mol)

    # Compute Drug-likeness & baseline MIIS Intelligence Score
    from ai.druglikeness import evaluate_drug_likeness
    from intelligence import calculate_miis

    # Accept the dashboard's legacy field as well as the canonical API names.
    # This prevents a selected target from silently falling back to EGFR.
    target_symbol = (
        (data.get("target_symbol") or data.get("target") or data.get("target_protein") or "EGFR")
        .strip()
        .upper()
    )
    scoring_version = (data.get("scoring_version") or "MIIS-1.1").strip()
    druglikeness_eval = evaluate_drug_likeness(mol)
    miis_res = calculate_miis(
        descriptors=descriptors,
        druglikeness_eval=druglikeness_eval,
        target_symbol=target_symbol,
        compound_smiles=canonical_smiles,
        compound_name=compound_name,
        version=scoring_version,
    )

    result: Dict[str, Any] = {
        "name": compound_name,
        "smiles": canonical_smiles,
        **descriptors,
        "descriptors": descriptors,
        "druglikeness": druglikeness_eval,
        "targets": targets,
        "target": target_symbol,
        "miis": miis_res.to_dict(),
        "svg2d": svg2d,
        "mblock": mblock,
    }
    if pubchem_data:
        result["pubchem"] = pubchem_data

    log_structured(
        logger,
        20,
        "Molecular analysis complete",
        endpoint="/analyze",
        compound=compound_name,
        smiles_len=len(canonical_smiles),
        miis_score=miis_res.score,
        miis_priority=miis_res.priority.value,
    )
    return jsonify(result)


@api_bp.route("/molecular-intelligence", methods=["POST"])
def molecular_intelligence() -> Any:
    """
    Run AI-powered Molecular Intelligence analysis (descriptors, drug-likeness, functional groups, similarity, AI summary).
    ---
    tags:
      - AI & Molecular Intelligence
    parameters:
      - in: body
        name: body
        required: true
        schema:
          type: object
          required:
            - smiles
          properties:
            smiles:
              type: string
              example: CC(=O)OC1=CC=CC=C1C(=O)O
    responses:
      200:
        description: Comprehensive molecular intelligence profile and evidence-based AI summary
      400:
        description: Invalid or missing SMILES string
    """
    from ai import analyze_molecular_intelligence
    from repository.cache_repository import global_cache

    validate_payload_size(request.content_length)

    data = request.get_json(silent=True) or {}
    smiles = validate_smiles(data.get("smiles", ""))

    cache_key = f"intel:{smiles}"
    cached_res = global_cache.get(cache_key)
    if cached_res is not None and isinstance(cached_res, dict):
        log_structured(logger, 10, "Cache hit for molecular intelligence", smiles=smiles[:30])
        return jsonify(cached_res), 200

    result = analyze_molecular_intelligence(smiles)
    global_cache.set(cache_key, result)

    log_structured(
        logger,
        20,
        "Molecular intelligence analysis complete",
        endpoint="/molecular-intelligence",
        smiles_len=len(smiles),
    )
    return jsonify(result), 200


@api_bp.route("/predict-admet", methods=["POST"])
def predict_admet_route() -> Any:
    """
    Run exploratory ADMET rule screens and explicitly labelled bundled artifacts.
    ---
    tags:
      - AI & ADMET Intelligence
    parameters:
      - in: body
        name: body
        required: true
        schema:
          type: object
          required:
            - smiles
          properties:
            smiles:
              type: string
              example: CC(=O)OC1=CC=CC=C1C(=O)O
    responses:
      200:
        description: Exploratory ADMET flags with artifact provenance and limitations
      400:
        description: Invalid or missing SMILES string
    """
    from ai.inference import predict_admet
    from repository.cache_repository import global_cache

    validate_payload_size(request.content_length)

    data = request.get_json(silent=True) or {}
    smiles = validate_smiles(data.get("smiles", ""))

    cache_key = f"admet:{smiles}"
    cached_res = global_cache.get(cache_key)
    if cached_res is not None and isinstance(cached_res, dict):
        log_structured(logger, 10, "Cache hit for ADMET prediction", smiles=smiles[:30])
        return jsonify(cached_res), 200

    result = predict_admet(smiles)
    global_cache.set(cache_key, result)

    log_structured(
        logger,
        20,
        "ADMET route prediction complete",
        endpoint="/predict-admet",
        smiles_len=len(smiles),
    )
    return jsonify(result), 200


@api_bp.route("/predict-affinity", methods=["POST"])
def predict_affinity_route() -> Any:
    """
    Generate an exploratory descriptor-based compound/target screening signal.
    ---
    tags:
      - AI & Binding Affinity
    parameters:
      - in: body
        name: body
        required: true
        schema:
          type: object
          required:
            - smiles
            - target_fasta
          properties:
            smiles:
              type: string
              example: CC(=O)OC1=CC=CC=C1C(=O)O
            target_fasta:
              type: string
              example: ">sp|P00533|EGFR_HUMAN\nMRPSGTAGAALLALLAALCPASRALEEKKVCQGTSNKLTQLGTFEDHFLSLQRMFNNCEVVLGNLEITYVQRNYDLSFLKTIQEVAGYVLIALNTVERIPLENLQIIRGNMYYENSYALAVLSNYDANKTGLKELPMRNLQEILHGAVRFSNNPALCNVESIQWRDIVSSDFLSNMSMDFQNHLGSCQKCDPSCPNGSCWGAGEENCQKLTKIICAQQCSGRCRGKSPSDCCHNQCAAGCTGPRESDCLVCRKFRDEATCKDTCPPLMLYNPTTYQMDVNPEGKYSFGATCVKKCPRNYVVTDHGSCVRACGADSYEMEEDGVRKCKKCEGPCRKVCNGIGIGEFKDSLSINATNIKHFKNCTSISGDLHILPVAFRGDSFTHTPPLDPQELDILKTVKEITGFLLIQAWPENRTDLHAFENLEIIRGRTKQHGQFSLAVVSLNITSLGLRSLKEISDGDVIISGNKNLCYANTINWKKLFGTSGQKTKIISNRGENSCKATGQVCHALCSPEGCWGPEPRDCVSCRNVSRGRECVDKCNLLEGEPREFVENSECIQCHPECLPQAMNITCTGRGPDNCIQCAHYIDGPHCVKTCPAGVMGENNTLVWKYADAGHVCHLCHPNCTYGCTGPGLEGCPTNGPKIPSIATGMVGALLLLLVVALGIGLFMRRRHIVRKRTLRRLLQERELVEPLTPSGEAPNQALLRILKETEFKKIKVLGSGAFGTVYKGLWIPEGEKVKIPVAIKELREATSPKANKEILDEAYVMASVDNPHVCRLLGICLTSTVQLITQLMPFGCLLDYVREHKDNIGSQYLLNWCVQIAKGMNYLEDRRLVHRDLAARNVLVKTPQHVKITDFGLAKLLGAEEKEYHAEGGKVPIKWMALESILHRIYTHQSDVWSYGVTVWELMTFGSKPYDGIPASEISSILEKGERLPQPPICTIDVYMIMVKCWMIDADSRPKFRELIIEFSKMARDPQRYLVIQGDERMHLPSPTDSNFYRALMDEEDMDDVVDADEYLIPQQGFFSSPSTSRTPLLSSLSATSNNSTVACIDRNGLQSCPIKEDSFLQRYSADPTGALTEDSIDDTFLPVPEYINQSVPKRPAGSVQNPVYHNQPLNPAPSRDPHYQDPHSTAVGNPEYLNTVQPTCVNSTFDSPAHWAQKGSHQISLDNPDYQQDFFPKEAKPNGIFKGSTAENAEYLRVAPQSSEFIGA"
    responses:
      200:
        description: Exploratory screening signal with method and limitation metadata
      400:
        description: Invalid or missing SMILES string or target FASTA sequence
    """
    from ai.binding_affinity import predict_binding_affinity
    from ai.target_database import get_target_fasta
    from api.validation import validate_target_fasta
    from repository.cache_repository import global_cache

    validate_payload_size(request.content_length)

    data = request.get_json(silent=True) or {}
    smiles = validate_smiles(data.get("smiles", "") or data.get("compound", ""))

    raw_fasta = data.get("target_fasta")
    raw_symbol = data.get("target_symbol") or data.get("target")

    if raw_fasta is not None and str(raw_fasta).strip():
        target_fasta = validate_target_fasta(str(raw_fasta).strip())
    elif raw_symbol is not None and str(raw_symbol).strip():
        sym = str(raw_symbol).strip()
        looked_up = get_target_fasta(sym)
        if not looked_up:
            from ai.protein import validate_protein_sequence

            if validate_protein_sequence(sym):
                looked_up = f">custom_target\n{sym}"
            else:
                looked_up = get_target_fasta("EGFR") or get_target_fasta("COX2")
        target_fasta = validate_target_fasta(looked_up)
    else:
        target_fasta = validate_target_fasta(get_target_fasta("EGFR") or get_target_fasta("COX2"))

    fasta_hash = abs(hash(target_fasta))
    cache_key = f"affinity:{smiles}:{fasta_hash}"
    cached_res = global_cache.get(cache_key)
    if cached_res is not None and isinstance(cached_res, dict):
        log_structured(logger, 10, "Cache hit for binding affinity prediction", smiles=smiles[:30])
        return jsonify(cached_res), 200

    result = predict_binding_affinity(smiles, target_fasta)
    global_cache.set(cache_key, result)

    log_structured(
        logger,
        20,
        "Binding affinity prediction complete",
        endpoint="/predict-affinity",
        smiles_len=len(smiles),
        classification=result["prediction"]["classification"],
    )
    return jsonify(result), 200


@api_bp.route("/screen-targets", methods=["POST"])
def screen_targets_route() -> Any:
    """
    Screen a small-molecule drug candidate against the 50-target protein database panel.
    ---
    tags:
      - AI & Virtual Screening
    parameters:
      - in: body
        name: body
        required: true
        schema:
          type: object
          required:
            - smiles
          properties:
            smiles:
              type: string
              example: CC(=O)OC1=CC=CC=C1C(=O)O
            top_n:
              type: integer
              example: 10
            export_format:
              type: string
              example: json
    responses:
      200:
        description: Virtual screening target rankings, polypharmacology summary, or CSV export
      400:
        description: Invalid or missing SMILES string
    """
    from ai.virtual_screening import screen_compound
    from repository.cache_repository import global_cache
    from utils.export import export_screening_csv

    validate_payload_size(request.content_length)

    data = request.get_json(silent=True) or {}
    smiles = validate_smiles(data.get("smiles", ""))
    top_n = max(1, min(50, int(data.get("top_n", 10))))
    target_symbols = data.get("target_symbols")

    # Format check: JSON vs CSV
    export_fmt = (
        (
            request.args.get("format")
            or data.get("export_format")
            or ("csv" if "text/csv" in request.headers.get("Accept", "") else "json")
        )
        .lower()
        .strip()
    )

    cache_key = f"screen:{smiles}"
    cached_res = global_cache.get(cache_key)

    if cached_res is not None and isinstance(cached_res, dict):
        log_structured(logger, 10, "Cache hit for virtual screening", smiles=smiles[:30])
        screening_result = cached_res
    else:
        screening_result = screen_compound(smiles, top_n=top_n, target_symbols=target_symbols)
        global_cache.set(cache_key, screening_result)

    if export_fmt == "csv":
        csv_data = export_screening_csv(screening_result["top_targets"])
        log_structured(logger, 20, "Exported virtual screening CSV", endpoint="/screen-targets")
        return (
            csv_data,
            200,
            {
                "Content-Type": "text/csv; charset=utf-8",
                "Content-Disposition": 'attachment; filename="virtual_screening_results.csv"',
            },
        )

    log_structured(
        logger,
        20,
        "Virtual screening route complete",
        endpoint="/screen-targets",
        smiles_len=len(smiles),
        total_screened=screening_result["total_targets_screened"],
    )
    return jsonify(screening_result), 200


@api_bp.route("/dock-molecule", methods=["POST"])
def dock_molecule_route() -> Any:
    """
    Prepare a 3D receptor/ligand viewer context with an explicitly labelled empirical reference score.
    ---
    tags:
      - AI & Molecular Docking
    parameters:
      - in: body
        name: body
        required: true
        schema:
          type: object
          required:
            - smiles
          properties:
            smiles:
              type: string
              example: CC(=O)OC1=CC=CC=C1C(=O)O
            target_symbol:
              type: string
              example: EGFR
            engine:
              type: string
              example: vina
    responses:
      200:
        description: 3D viewer payload, illustrative annotations, and an empirical reference score; no native docking is executed
      400:
        description: Invalid or missing SMILES string or target symbol
    """
    from ai.docking import dock_molecule
    from repository.cache_repository import global_cache

    validate_payload_size(request.content_length)

    data = request.get_json(silent=True) or {}
    smiles = validate_smiles(data.get("smiles", ""))
    target_symbol = (data.get("target_symbol") or "EGFR").strip().upper()
    engine_type = (data.get("engine") or "vina").strip().lower()

    cache_key = f"dock:{smiles}:{target_symbol}"
    cached_res = global_cache.get(cache_key)

    if cached_res is not None and isinstance(cached_res, dict):
        log_structured(logger, 10, "Cache hit for molecular docking", smiles=smiles[:30])
        return jsonify(cached_res), 200

    result = dock_molecule(smiles, target_symbol_or_pdb=target_symbol, engine_type=engine_type)
    global_cache.set(cache_key, result)

    log_structured(
        logger,
        20,
        "Molecular docking route complete",
        endpoint="/dock-molecule",
        smiles_len=len(smiles),
        target=target_symbol,
        binding_energy=result["docking"]["binding_energy"],
    )
    return jsonify(result), 200


@api_bp.route("/repurpose-drug", methods=["POST"])
def repurpose_drug_route() -> Any:
    """
    Perform AI-assisted drug repurposing analysis connecting drugs, targets, diseases, and pathways.
    ---
    tags:
      - AI & Drug Repurposing
    parameters:
      - in: body
        name: body
        required: true
        schema:
          type: object
          required:
            - drug
          properties:
            drug:
              type: string
              example: Aspirin
            top_n:
              type: integer
              example: 5
            format:
              type: string
              example: json
    responses:
      200:
        description: Ranked candidate diseases, normalized confidence scores, supporting targets/pathways, and scientific summary
      400:
        description: Invalid or missing drug parameter
    """
    from ai.graph_builder import get_global_knowledge_graph
    from utils.export import export_graphml, export_repurposing_csv

    validate_payload_size(request.content_length)

    data = request.get_json(silent=True) or {}
    drug_input = str(data.get("drug") or data.get("drug_input") or data.get("smiles") or "").strip()

    if not drug_input:
        from utils.exceptions import ValidationError

        raise ValidationError("Missing required 'drug' or 'smiles' parameter in JSON payload.")

    top_n = max(1, min(20, int(data.get("top_n", 5))))
    export_fmt = (
        (
            request.args.get("format")
            or data.get("format")
            or ("csv" if "text/csv" in request.headers.get("Accept", "") else "json")
        )
        .lower()
        .strip()
    )

    result = graph_service.get_repurposing_analysis(drug_input, top_n=top_n)

    if export_fmt == "csv":
        csv_data = export_repurposing_csv(result)
        return (
            csv_data,
            200,
            {
                "Content-Type": "text/csv; charset=utf-8",
                "Content-Disposition": f'attachment; filename="{result["drug"]["name"]}_repurposing.csv"',
            },
        )
    elif export_fmt == "graphml":
        graph_backend = get_global_knowledge_graph()
        xml_data = export_graphml(graph_backend)
        return (
            xml_data,
            200,
            {
                "Content-Type": "application/xml; charset=utf-8",
                "Content-Disposition": 'attachment; filename="knowledge_graph.graphml"',
            },
        )

    log_structured(
        logger,
        20,
        "Drug repurposing route complete",
        endpoint="/repurpose-drug",
        drug=result["drug"]["name"],
        top_candidate=(
            result["candidate_diseases"][0]["name"] if result["candidate_diseases"] else None
        ),
    )
    return jsonify(result), 200


@api_bp.route("/drug-network/<path:drug>", methods=["GET"])
def get_drug_network_route(drug: str) -> Any:
    """
    Retrieve Cytoscape.js compatible neighborhood graph for a specific drug.
    ---
    tags:
      - Knowledge Graph & Visualization
    parameters:
      - name: drug
        in: path
        type: string
        required: true
        description: Drug name (e.g. Aspirin)
      - name: depth
        in: query
        type: integer
        required: false
        description: Traversal depth (default 2)
    responses:
      200:
        description: Cytoscape.js nodes, edges, groups, metadata, and layout payload
    """
    depth = max(1, min(4, int(request.args.get("depth", 2))))
    graph_payload = graph_service.get_drug_network_graph(drug, depth=depth)
    return jsonify(graph_payload), 200


@api_bp.route("/disease-network/<path:disease>", methods=["GET"])
def get_disease_network_route(disease: str) -> Any:
    """
    Retrieve Cytoscape.js compatible neighborhood graph for a specific disease.
    ---
    tags:
      - Knowledge Graph & Visualization
    parameters:
      - name: disease
        in: path
        type: string
        required: true
        description: Disease title (e.g. Colorectal Cancer)
      - name: depth
        in: query
        type: integer
        required: false
        description: Traversal depth (default 2)
    responses:
      200:
        description: Cytoscape.js nodes, edges, groups, metadata, and layout payload
    """
    depth = max(1, min(4, int(request.args.get("depth", 2))))
    graph_payload = graph_service.get_disease_network_graph(disease, depth=depth)
    return jsonify(graph_payload), 200


@api_bp.route("/graph-statistics", methods=["GET"])
def get_graph_statistics_route() -> Any:
    """
    Retrieve global Biomedical Knowledge Graph statistics and topological metrics.
    ---
    tags:
      - Knowledge Graph & Visualization
    responses:
      200:
        description: Total nodes, edges, connected components, average degree, density, and breakdowns
    """
    stats = graph_service.get_graph_stats()
    return jsonify(stats), 200


@api_bp.route("/simulate-complex", methods=["POST"])
def simulate_complex_route() -> Any:
    """
    Execute molecular dynamics simulation and evaluate ligand-receptor binding stability.
    ---
    tags:
      - AI & Molecular Dynamics
    parameters:
      - in: body
        name: body
        required: true
        schema:
          type: object
          required:
            - smiles
          properties:
            smiles:
              type: string
              example: CC(=O)OC1=CC=CC=C1C(=O)O
            target_symbol:
              type: string
              example: EGFR
            simulation_time_ns:
              type: number
              example: 10.0
            engine:
              type: string
              example: openmm
            format:
              type: string
              example: json
    responses:
      200:
        description: Trajectory metrics, thermodynamic energy profile, MM/GBSA free energy, stability classification, and simulation report
      400:
        description: Invalid or missing SMILES string
    """
    from utils.export import export_simulation_csv, export_simulation_report

    validate_payload_size(request.content_length)

    data = request.get_json(silent=True) or {}
    smiles = validate_smiles(data.get("smiles", ""))
    target_symbol = str(data.get("target_symbol") or "EGFR").strip()
    sim_time_ns = max(1.0, min(100.0, float(data.get("simulation_time_ns", 10.0))))
    engine_type = str(data.get("engine") or "openmm").strip()

    export_fmt = (
        (
            request.args.get("format")
            or data.get("format")
            or ("csv" if "text/csv" in request.headers.get("Accept", "") else "json")
        )
        .lower()
        .strip()
    )

    result = simulation_service.run_complex_simulation(
        smiles=smiles,
        target_symbol=target_symbol,
        simulation_time_ns=sim_time_ns,
        engine_type=engine_type,
    )

    if export_fmt == "csv":
        csv_data = export_simulation_csv(result)
        return (
            csv_data,
            200,
            {
                "Content-Type": "text/csv; charset=utf-8",
                "Content-Disposition": f'attachment; filename="{target_symbol}_md_trajectory.csv"',
            },
        )
    elif export_fmt == "report":
        report_text = export_simulation_report(result)
        return (
            report_text,
            200,
            {
                "Content-Type": "text/plain; charset=utf-8",
                "Content-Disposition": f'attachment; filename="{target_symbol}_simulation_report.txt"',
            },
        )

    log_structured(
        logger,
        20,
        "Simulate complex route complete",
        endpoint="/simulate-complex",
        target=target_symbol,
        job_id=result.get("job_id"),
        stability=result.get("stability", {}).get("classification"),
    )
    return jsonify(result), 200


@api_bp.route("/analyze-sar", methods=["POST"])
def analyze_sar_route() -> Any:
    """
    Structure–Activity Relationship (SAR) analysis.
    ---
    tags:
      - AI & Lead Optimization
    parameters:
      - in: body
        name: body
        required: true
        schema:
          type: object
          required:
            - smiles
          properties:
            smiles:
              type: string
              example: CC(=O)OC1=CC=CC=C1C(=O)O
            target_symbol:
              type: string
              example: EGFR
            format:
              type: string
              example: json
    responses:
      200:
        description: SAR activity cliffs, trends, functional group impact, and optimization vectors
      400:
        description: Invalid or missing SMILES string
    """
    from services import lead_optimization_service
    from utils.export import export_sar_report

    validate_payload_size(request.content_length)
    data = request.get_json(silent=True) or {}
    smiles = validate_smiles(data.get("smiles", ""))
    target_symbol = str(data.get("target_symbol") or "EGFR").strip()

    export_fmt = (
        (
            request.args.get("format")
            or data.get("format")
            or ("report" if "text/plain" in request.headers.get("Accept", "") else "json")
        )
        .lower()
        .strip()
    )

    result = lead_optimization_service.run_sar_analysis(smiles, target_symbol=target_symbol)

    if export_fmt == "report":
        report_text = export_sar_report(result)
        return (
            report_text,
            200,
            {
                "Content-Type": "text/plain; charset=utf-8",
                "Content-Disposition": f'attachment; filename="{target_symbol}_sar_report.txt"',
            },
        )

    log_structured(
        logger, 20, "SAR analysis route complete", endpoint="/analyze-sar", target=target_symbol
    )
    return jsonify(result), 200


@api_bp.route("/optimize-lead", methods=["POST"])
def optimize_lead_route() -> Any:
    """
    Multi-objective lead optimization.
    ---
    tags:
      - AI & Lead Optimization
    parameters:
      - in: body
        name: body
        required: true
        schema:
          type: object
          required:
            - smiles
          properties:
            smiles:
              type: string
              example: CC(=O)OC1=CC=CC=C1C(=O)O
            target_symbol:
              type: string
              example: EGFR
            top_n:
              type: integer
              example: 10
            weights:
              type: object
            format:
              type: string
              example: json
    responses:
      200:
        description: Baseline score, ranked optimization candidates, SAR analysis, and medchem recommendations
      400:
        description: Invalid or missing SMILES string
    """
    from services import lead_optimization_service
    from utils.export import export_medchem_report, export_optimization_csv

    validate_payload_size(request.content_length)
    data = request.get_json(silent=True) or {}
    smiles = validate_smiles(data.get("smiles", ""))
    target_symbol = str(data.get("target_symbol") or "EGFR").strip()
    top_n = max(1, min(50, int(data.get("top_n", 10))))
    weights_dict = data.get("weights")

    export_fmt = (
        (
            request.args.get("format")
            or data.get("format")
            or ("csv" if "text/csv" in request.headers.get("Accept", "") else "json")
        )
        .lower()
        .strip()
    )

    result = lead_optimization_service.run_lead_optimization(
        smiles, target_symbol=target_symbol, weights_dict=weights_dict, top_n=top_n
    )

    if export_fmt == "csv":
        csv_data = export_optimization_csv(result)
        return (
            csv_data,
            200,
            {
                "Content-Type": "text/csv; charset=utf-8",
                "Content-Disposition": f'attachment; filename="{target_symbol}_lead_optimization.csv"',
            },
        )
    elif export_fmt == "report":
        report_text = export_medchem_report(result)
        return (
            report_text,
            200,
            {
                "Content-Type": "text/plain; charset=utf-8",
                "Content-Disposition": f'attachment; filename="{target_symbol}_medchem_report.txt"',
            },
        )

    log_structured(
        logger, 20, "Optimize lead route complete", endpoint="/optimize-lead", target=target_symbol
    )
    return jsonify(result), 200


@api_bp.route("/suggest-bioisosteres", methods=["POST"])
def suggest_bioisosteres_route() -> Any:
    """
    Bioisosteric replacement suggestions.
    ---
    tags:
      - AI & Lead Optimization
    parameters:
      - in: body
        name: body
        required: true
        schema:
          type: object
          required:
            - smiles
          properties:
            smiles:
              type: string
              example: CC(=O)OC1=CC=CC=C1C(=O)O
            target_groups:
              type: array
              items:
                type: string
            format:
              type: string
              example: json
    responses:
      200:
        description: Functional group replacements with expected potency, ADMET, and SA impact
      400:
        description: Invalid or missing SMILES string
    """
    from services import lead_optimization_service
    from utils.export import export_bioisostere_csv

    validate_payload_size(request.content_length)
    data = request.get_json(silent=True) or {}
    smiles = validate_smiles(data.get("smiles", ""))
    target_groups = data.get("target_groups")

    export_fmt = (
        (
            request.args.get("format")
            or data.get("format")
            or ("csv" if "text/csv" in request.headers.get("Accept", "") else "json")
        )
        .lower()
        .strip()
    )

    result = lead_optimization_service.run_bioisostere_suggestions(
        smiles, target_groups=target_groups
    )

    if export_fmt == "csv":
        csv_data = export_bioisostere_csv(result)
        return (
            csv_data,
            200,
            {
                "Content-Type": "text/csv; charset=utf-8",
                "Content-Disposition": 'attachment; filename="bioisostere_suggestions.csv"',
            },
        )

    log_structured(
        logger, 20, "Suggest bioisosteres route complete", endpoint="/suggest-bioisosteres"
    )
    return jsonify(result), 200


@api_bp.route("/scaffold/<path:compound>", methods=["GET"])
def scaffold_route(compound: str) -> Any:
    """
    Murcko scaffold and privileged scaffold analysis.
    ---
    tags:
      - AI & Lead Optimization
    parameters:
      - in: path
        name: compound
        required: true
        type: string
        description: Drug name (e.g. Aspirin) or URL-encoded SMILES string
    responses:
      200:
        description: Murcko scaffold, generic framework, ring systems, and scaffold frequency
      400:
        description: Invalid query string
    """
    from services import lead_optimization_service

    query = validate_search_query(compound)
    result = lead_optimization_service.run_scaffold_analysis(query)

    log_structured(logger, 20, "Scaffold route complete", endpoint="/scaffold", query=query[:30])
    return jsonify(result), 200


@api_bp.route("/projects", methods=["GET", "POST"])
def projects_route() -> Any:
    """Workspace project management endpoint."""
    project_manager = current_app.extensions["project_manager"]

    if request.method == "POST":
        data = request.get_json() or {}
        name = data.get("name", "New Project")
        desc = data.get("description", "")
        tags = data.get("tags", [])
        if (
            not isinstance(name, str)
            or not name.strip()
            or len(name) > 120
            or not isinstance(desc, str)
            or len(desc) > 2000
            or not isinstance(tags, list)
            or len(tags) > 20
            or any(not isinstance(tag, str) or len(tag) > 80 for tag in tags)
        ):
            raise ValidationError("Provide a project name, description and a list of short tags.")
        proj = project_manager.create_project(name=name.strip(), description=desc, tags=tags)
        return jsonify(proj.to_dict()), 201

    projects = [p.to_dict() for p in project_manager.list_projects()]
    return jsonify({"projects": projects, "total": len(projects)}), 200


@api_bp.route("/projects/<project_id>", methods=["GET"])
def get_project_route(project_id: str) -> Any:
    """Get project by ID."""
    project_manager = current_app.extensions["project_manager"]

    proj = project_manager.get_project(project_id)
    if not proj:
        return jsonify({"error": "Project not found", "status_code": 404}), 404
    return jsonify(proj.to_dict()), 200


@api_bp.route("/compare", methods=["POST"])
def compare_molecules_route() -> Any:
    """Side-by-side molecule comparison endpoint."""
    from workspace.comparison_engine import MoleculeComparisonEngine

    data = request.get_json() or {}
    smiles_list = data.get("smiles_list", [])
    if not smiles_list or not isinstance(smiles_list, list):
        return jsonify({"error": "smiles_list must be a non-empty array", "status_code": 400}), 400

    res = MoleculeComparisonEngine.compare_molecules(smiles_list)
    return jsonify(res), 200


@api_bp.route("/report", methods=["POST"])
def generate_report_route() -> Any:
    """Publication report builder endpoint."""
    from workspace.report_builder import ReportBuilder

    data = request.get_json() or {}
    smiles = data.get("smiles", "CC(=O)OC1=CC=CC=C1C(=O)O")
    title = data.get("title", "Drug Candidate Analysis Report")

    res = ReportBuilder.build_report(smiles=smiles, title=title)
    return jsonify(res), 200


# ── AI Copilot Endpoints ───────────────────────────────────────────────────────
@api_bp.route("/copilot/run", methods=["POST"])
def copilot_run_route() -> Any:
    """Master Copilot workflow execution endpoint."""
    from services import copilot_service

    data = request.get_json() or {}
    smiles_or_name = data.get("smiles_or_name", "Aspirin")
    target_symbol = data.get("target_symbol", "EGFR")
    async_mode = data.get("async_mode", False)

    res = copilot_service.run_copilot_workflow(
        smiles_or_name=smiles_or_name,
        target_symbol=target_symbol,
        async_mode=async_mode,
    )
    status_code = 202 if async_mode else 200
    return jsonify(res), status_code


@api_bp.route("/copilot/status/<workflow_id>", methods=["GET"])
def copilot_status_route(workflow_id: str) -> Any:
    """Retrieve Copilot workflow progress or result status."""
    from services import copilot_service

    res = copilot_service.get_workflow_status(workflow_id)
    if not res:
        return jsonify({"error": "Workflow ID not found", "status_code": 404}), 404
    return jsonify(res), 200


@api_bp.route("/copilot/history", methods=["GET"])
def copilot_history_route() -> Any:
    """Retrieve history of all Copilot executions."""
    from services import copilot_service

    history = copilot_service.get_workflow_history()
    return jsonify({"history": history, "total": len(history)}), 200


@api_bp.route("/copilot/explain", methods=["POST"])
def copilot_explain_route() -> Any:
    """Generate structured explanations for workflow results."""
    from services import copilot_service

    data = request.get_json() or {}
    explanations = copilot_service.explain_results(data)
    return jsonify({"explanations": explanations}), 200


@api_bp.route("/copilot/recommend", methods=["POST"])
def copilot_recommend_route() -> Any:
    """Generate AI recommendations for workflow results."""
    from services import copilot_service

    data = request.get_json() or {}
    recommendations = copilot_service.recommend_optimizations(data)
    return jsonify({"recommendations": recommendations}), 200


@api_bp.route("/copilot/assistant", methods=["POST"])
def copilot_assistant_route() -> Any:
    """Deterministic Research Assistant Q&A endpoint."""
    from services import copilot_service

    data = request.get_json() or {}
    question = data.get("question", "What is the best predicted target?")
    context = data.get("context_results", {})

    ans = copilot_service.ask_assistant(question=question, context_results=context)
    return jsonify(ans), 200


# ── Molevia Interaction Intelligence Score (MIIS) Endpoints ───────────────


@api_bp.route("/intelligence/score", methods=["POST"])
def intelligence_score_route() -> Any:
    """
    Calculate the Molevia Interaction Intelligence Score (MIIS) for a compound-target pair.
    Integrates binding affinity, docking energy, ADMET safety, drug-likeness, and target confidence.
    ---
    tags:
      - Molevia Intelligence (MIIS)
    parameters:
      - in: body
        name: body
        required: true
        schema:
          type: object
          properties:
            smiles:
              type: string
              example: CC(=O)OC1=CC=CC=C1C(=O)O
            target:
              type: string
              example: EGFR
            analysis_results:
              type: object
    responses:
      200:
        description: Standardized MIIS score, component breakdown, penalties, confidence, and explanations.
    """
    from intelligence import calculate_miis

    validate_payload_size(request.content_length)
    data = request.get_json(silent=True) or {}

    smiles = data.get("smiles") or data.get("compound") or ""
    target_symbol = (data.get("target") or data.get("target_symbol") or "EGFR").strip().upper()
    compound_name = data.get("name") or data.get("compound_name")

    analysis = data.get("analysis_results") or {}

    # Extract or infer modalities
    affinity_data = (
        data.get("affinity_data") or analysis.get("affinity") or analysis.get("binding_affinity")
    )
    docking_data = data.get("docking_data") or analysis.get("docking")
    admet_data = data.get("admet_data") or analysis.get("admet")
    descriptors = data.get("descriptors") or analysis.get("descriptors")
    druglikeness_eval = data.get("druglikeness") or analysis.get("druglikeness")
    target_data = data.get("target_data") or analysis.get("target_data")

    # If SMILES provided but analysis missing, calculate required core properties
    if smiles and not descriptors:
        try:
            from ai.druglikeness import evaluate_drug_likeness
            from services.descriptor_service import calculate_descriptors, parse_smiles

            mol = parse_smiles(smiles)
            descriptors = calculate_descriptors(mol)
            druglikeness_eval = evaluate_drug_likeness(mol)
        except Exception as e:
            logger.warning(f"Failed to calculate on-the-fly descriptors for MIIS: {e}")

    if smiles and not admet_data:
        try:
            from ai.inference import predict_admet

            admet_data = predict_admet(smiles)
        except Exception as e:
            logger.warning(f"Failed to calculate on-the-fly ADMET for MIIS: {e}")

    scoring_version = (data.get("scoring_version") or data.get("version") or "MIIS-1.0").strip()

    result = calculate_miis(
        affinity_data=affinity_data,
        docking_data=docking_data,
        admet_data=admet_data,
        descriptors=descriptors,
        druglikeness_eval=druglikeness_eval,
        target_data=target_data,
        target_symbol=target_symbol,
        compound_smiles=smiles,
        compound_name=compound_name,
        version=scoring_version,
    )

    log_structured(
        logger,
        20,
        "MIIS score computed",
        endpoint="/intelligence/score",
        target=target_symbol,
        score=result.score,
        priority=result.priority.value,
        confidence=result.confidence,
        version=scoring_version,
    )
    return jsonify(result.to_dict()), 200


@api_bp.route("/intelligence/prioritize", methods=["POST"])
def intelligence_prioritize_route() -> Any:
    """
    Rank and prioritize a batch of analyzed drug candidates against a therapeutic target protein.
    ---
    tags:
      - Molevia Intelligence (MIIS)
    parameters:
      - in: body
        name: body
        required: true
        schema:
          type: object
          required:
            - candidates
          properties:
            candidates:
              type: array
              items:
                type: object
            target:
              type: string
              example: EGFR
            scoring_version:
              type: string
              example: MIIS-1.1
    responses:
      200:
        description: Sorted list of prioritized candidates with component breakdowns and comparative summary.
    """
    from intelligence import prioritize_candidates

    validate_payload_size(request.content_length)
    data = request.get_json(silent=True) or {}

    candidates = data.get("candidates", [])
    target_symbol = (data.get("target") or data.get("target_symbol") or "EGFR").strip().upper()
    scoring_version = (data.get("scoring_version") or data.get("version") or "MIIS-1.0").strip()

    if not isinstance(candidates, list) or len(candidates) == 0:
        raise ValidationError("No candidates provided in 'candidates' list.")

    ranked = prioritize_candidates(candidates, target_symbol=target_symbol, version=scoring_version)

    response_payload = {
        "target": target_symbol,
        "total_candidates": len(ranked),
        "prioritized_candidates": [c.to_dict() for c in ranked],
        "top_candidate": ranked[0].to_dict() if ranked else None,
        "version": scoring_version,
        "disclaimer": "MIIS is a computational prioritization score and is not a substitute for experimental validation.",
    }

    log_structured(
        logger,
        20,
        "Batch candidate prioritization complete",
        endpoint="/intelligence/prioritize",
        target=target_symbol,
        count=len(ranked),
        top_score=ranked[0].miis.score if ranked else 0,
        version=scoring_version,
    )
    return jsonify(response_payload), 200


@api_bp.route("/intelligence/decision", methods=["POST"])
def intelligence_decision_route() -> Any:
    """
    Generate an explainable scientific decision and actionable wet-lab prescription for a compound.
    ---
    tags:
      - Molevia Intelligence (MIIS)
    parameters:
      - in: body
        name: body
        required: true
        schema:
          type: object
          properties:
            smiles:
              type: string
              example: CC(=O)Oc1ccccc1C(=O)O
            target:
              type: string
              example: EGFR
            name:
              type: string
              example: Aspirin
            scoring_version:
              type: string
              example: MIIS-1.1
    responses:
      200:
        description: Structured explainable scientific decision, key strengths, bottlenecks, and recommendations.
    """
    from intelligence import calculate_miis

    validate_payload_size(request.content_length)
    data = request.get_json(silent=True) or {}

    smiles = data.get("smiles") or data.get("compound") or ""
    target_symbol = (data.get("target") or data.get("target_symbol") or "EGFR").strip().upper()
    compound_name = data.get("name") or data.get("compound_name")
    scoring_version = (data.get("scoring_version") or data.get("version") or "MIIS-1.1").strip()

    analysis = data.get("analysis_results") or {}
    affinity_data = (
        data.get("affinity_data") or analysis.get("affinity") or analysis.get("binding_affinity")
    )
    docking_data = data.get("docking_data") or analysis.get("docking")
    admet_data = data.get("admet_data") or analysis.get("admet")
    descriptors = data.get("descriptors") or analysis.get("descriptors")
    druglikeness_eval = data.get("druglikeness") or analysis.get("druglikeness")
    target_data = data.get("target_data") or analysis.get("target_data")

    # If SMILES provided but analysis missing, calculate required core properties
    if smiles and not descriptors:
        try:
            from ai.druglikeness import evaluate_drug_likeness
            from services.descriptor_service import calculate_descriptors, parse_smiles

            mol = parse_smiles(smiles)
            descriptors = calculate_descriptors(mol)
            druglikeness_eval = evaluate_drug_likeness(mol)
        except Exception as e:
            logger.warning(f"Failed to calculate descriptors for decision route: {e}")

    if smiles and not admet_data:
        try:
            from ai.inference import predict_admet

            admet_data = predict_admet(smiles)
        except Exception as e:
            logger.warning(f"Failed to calculate ADMET for decision route: {e}")

    result = calculate_miis(
        affinity_data=affinity_data,
        docking_data=docking_data,
        admet_data=admet_data,
        descriptors=descriptors,
        druglikeness_eval=druglikeness_eval,
        target_data=target_data,
        target_symbol=target_symbol,
        compound_smiles=smiles,
        compound_name=compound_name,
        version=scoring_version,
    )

    decision_dict = result.decision.to_dict() if result.decision else {}

    payload = {
        "compound_name": compound_name or smiles,
        "compound_smiles": smiles,
        "target_symbol": target_symbol,
        "version": scoring_version,
        "score": result.score,
        "confidence": result.confidence,
        "priority": result.priority.value,
        "decision": decision_dict,
    }

    log_structured(
        logger,
        20,
        "Scientific decision formulated",
        endpoint="/intelligence/decision",
        target=target_symbol,
        action=decision_dict.get("action"),
        status=decision_dict.get("status"),
        version=scoring_version,
    )
    return jsonify(payload), 200


# ── Target Specificity & Evidence Provenance Endpoints ─────────────────────


@api_bp.route("/specificity/analyze", methods=["POST"])
@api_bp.route("/v1/specificity/analyze", methods=["POST"])
def specificity_analyze_route() -> Any:
    """
    Evaluate Counterfactual Target Specificity (CTSE) and compute Molevia Specificity Index (MSI).
    ---
    tags:
      - Specificity & Evidence
    parameters:
      - in: body
        name: body
        required: true
        schema:
          type: object
          required:
            - smiles
          properties:
            smiles:
              type: string
              example: COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1
            target:
              type: string
              example: EGFR
            compound_name:
              type: string
              example: Gefitinib
    responses:
      200:
        description: CTSE counterfactual evaluations, background distributions, and MSI score.
      400:
        description: Invalid SMILES or input parameters.
    """
    from services.descriptor_service import parse_smiles
    from services.specificity_service import analyze_target_specificity

    validate_payload_size(request.content_length)
    data = request.get_json(silent=True) or {}

    smiles = data.get("smiles") or data.get("compound") or ""
    target_symbol = (data.get("target") or data.get("target_symbol") or "EGFR").strip().upper()
    compound_name = data.get("name") or data.get("compound_name")
    req_aff = data.get("affinity_score") or data.get("requested_affinity")

    if not smiles:
        return jsonify({"error": "Missing required 'smiles' parameter."}), 400

    try:
        parse_smiles(smiles)
    except Exception as e:
        return jsonify({"error": f"Invalid SMILES string: {str(e)}"}), 400

    result = analyze_target_specificity(
        smiles=smiles,
        target=target_symbol,
        compound_name=compound_name,
        requested_affinity=float(req_aff) if req_aff is not None else None,
    )

    return jsonify(result), 200


@api_bp.route("/evidence/evaluate", methods=["POST"])
@api_bp.route("/v1/evidence/evaluate", methods=["POST"])
def evidence_evaluate_route() -> Any:
    """
    Evaluate Evidence Quality, Provenance, Chemical Space Applicability Domain,
    and Cross-Modal Concordance.
    ---
    tags:
      - Specificity & Evidence
    responses:
      200:
        description: Comprehensive evidence quality report.
    """
    from services.descriptor_service import parse_smiles
    from services.specificity_service import evaluate_evidence_quality

    validate_payload_size(request.content_length)
    data = request.get_json(silent=True) or {}

    smiles = data.get("smiles") or data.get("compound") or ""
    target_symbol = (data.get("target") or data.get("target_symbol") or "EGFR").strip().upper()

    if not smiles:
        return jsonify({"error": "Missing required 'smiles' parameter."}), 400

    try:
        parse_smiles(smiles)
    except Exception as e:
        return jsonify({"error": f"Invalid SMILES string: {str(e)}"}), 400

    analysis = data.get("analysis_results") or {}
    affinity_data = (
        data.get("affinity_data") or analysis.get("affinity") or analysis.get("binding_affinity")
    )
    docking_data = data.get("docking_data") or analysis.get("docking")
    admet_data = data.get("admet_data") or analysis.get("admet")
    descriptors = data.get("descriptors") or analysis.get("descriptors")

    result = evaluate_evidence_quality(
        smiles=smiles,
        target=target_symbol,
        affinity_data=affinity_data,
        docking_data=docking_data,
        admet_data=admet_data,
        descriptors=descriptors,
    )

    return jsonify(result), 200
