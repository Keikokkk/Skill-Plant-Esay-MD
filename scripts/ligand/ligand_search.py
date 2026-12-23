#!/usr/bin/env python3
"""Step 1 (Ligand): CAS resolution via PubChem PUG-REST + RN Xref verification + NCI CACTUS fallback."""

from __future__ import annotations

import json
import re
import ssl
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

PUBCHEM_BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"
CACTUS_BASE = "https://cactus.nci.nih.gov/chemical/structure"
CAS_RE = re.compile(r"^\d{2,7}-\d{2}-\d$")


def _http_json(url: str, timeout: int = 30) -> Any:
    req = urllib.request.Request(url, headers={"User-Agent": "easy-MD/3.0"})
    with urllib.request.urlopen(req, context=ssl.create_default_context(), timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8"))


def _http_text(url: str, timeout: int = 30) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "easy-MD/3.0"})
    with urllib.request.urlopen(req, context=ssl.create_default_context(), timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace").strip()


def _verify_cas_xref(cid: int, cas: str, timeout: int = 20) -> bool:
    try:
        data = _http_json(f"{PUBCHEM_BASE}/cid/{cid}/xrefs/RN/JSON", timeout=timeout)
        rns = (
            data.get("InformationList", {})
            .get("Information", [{}])[0]
            .get("RN", [])
            or []
        )
        return any(str(rn).strip() == cas.strip() for rn in rns)
    except Exception:
        return False


def _pubchem_properties(cid: int, timeout: int = 30) -> dict[str, Any]:
    props = "IsomericSMILES,CanonicalSMILES,MolecularFormula,MolecularWeight,IUPACName,Title"
    data = _http_json(f"{PUBCHEM_BASE}/cid/{cid}/property/{props}/JSON", timeout=timeout)
    row = data["PropertyTable"]["Properties"][0]
    iso = row.get("SMILES") or row.get("IsomericSMILES")
    can = row.get("ConnectivitySMILES") or row.get("CanonicalSMILES")
    return {
        "cid": int(row.get("CID", cid)),
        "title": row.get("Title") or row.get("IUPACName") or f"CID_{cid}",
        "iupac_name": row.get("IUPACName"),
        "formula": row.get("MolecularFormula"),
        "molecular_weight": float(row["MolecularWeight"]) if row.get("MolecularWeight") else None,
        "isomeric_smiles": iso or can,
        "canonical_smiles": can or iso,
    }


def _pubchem_title_from_synonyms(cid: int, fallback: str, timeout: int = 20) -> str:
    try:
        data = _http_json(f"{PUBCHEM_BASE}/cid/{cid}/synonyms/JSON", timeout=timeout)
        syns = (
            data.get("InformationList", {})
            .get("Information", [{}])[0]
            .get("Synonym", [])
            or []
        )
        for s in syns[:15]:
            s_clean = str(s).strip()
            if s_clean and not CAS_RE.match(s_clean) and not s_clean.upper().startswith(("CID", "SCHEMBL", "DTXSID", "CHEBI:", "UNII-")) and len(s_clean) <= 40:
                return s_clean
    except Exception:
        pass
    return fallback


def search_ligand_by_cas_or_name(
    query: str,
    *,
    verify_xref: bool = True,
    timeout: int = 30,
) -> dict[str, Any]:
    """Resolve CAS number (preferred) or compound name to verified PubChem metadata & IsomericSMILES."""
    q = str(query).strip()
    is_cas = bool(CAS_RE.match(q))
    encoded = urllib.parse.quote(q, safe="")
    candidate_cids: list[int] = []
    source = "PubChem PUG-REST"

    try:
        cid_resp = _http_json(f"{PUBCHEM_BASE}/name/{encoded}/cids/JSON", timeout=timeout)
        candidate_cids = [int(c) for c in (cid_resp.get("IdentifierList", {}).get("CID") or [])]
    except Exception:
        candidate_cids = []

    if candidate_cids:
        chosen_cid = candidate_cids[0]
        cas_verified = False
        if is_cas and verify_xref:
            for cid in candidate_cids[:5]:
                if _verify_cas_xref(cid, q, timeout=timeout):
                    chosen_cid = cid
                    cas_verified = True
                    break
        props = _pubchem_properties(chosen_cid, timeout=timeout)
        common_name = props.get("title") or _pubchem_title_from_synonyms(chosen_cid, q, timeout=timeout)
        return {
            "input": q,
            "cas": q if is_cas else None,
            "cas_verified": cas_verified if is_cas else None,
            "candidate_cids": candidate_cids[:5],
            "cid": props["cid"],
            "name": common_name,
            "iupac_name": props.get("iupac_name"),
            "formula": props.get("formula"),
            "molecular_weight": props.get("molecular_weight"),
            "isomeric_smiles": props["isomeric_smiles"],
            "canonical_smiles": props["canonical_smiles"],
            "source": source,
        }

    # Fallback: NCI CACTUS Chemical Identifier Resolver
    try:
        smi = _http_text(f"{CACTUS_BASE}/{encoded}/smiles", timeout=timeout)
        if smi and not smi.lower().startswith("<html"):
            return {
                "input": q,
                "cas": q if is_cas else None,
                "cas_verified": False if is_cas else None,
                "candidate_cids": [],
                "cid": None,
                "name": q,
                "iupac_name": None,
                "formula": None,
                "molecular_weight": None,
                "isomeric_smiles": smi.splitlines()[0].strip(),
                "canonical_smiles": smi.splitlines()[0].strip(),
                "source": "NCI CACTUS fallback",
            }
    except Exception as exc:
        raise RuntimeError(f"Failed to resolve ligand '{q}' from PubChem and NCI CACTUS: {exc}") from exc

    raise RuntimeError(f"Ligand '{q}' could not be resolved from PubChem or NCI CACTUS.")


def download_pubchem_sdf(cid: int, output_path: str | Path, timeout: int = 60) -> Path | None:
    """Download PubChem 3D SDF (or 2D SDF if 3D unavailable) for raw archival."""
    target = Path(output_path)
    target.parent.mkdir(parents=True, exist_ok=True)
    for rec_type in ("3d", "2d"):
        url = f"{PUBCHEM_BASE}/cid/{cid}/record/SDF?record_type={rec_type}"
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "easy-MD/3.0"})
            with urllib.request.urlopen(req, context=ssl.create_default_context(), timeout=timeout) as resp:
                payload = resp.read()
            if b"V2000" in payload or b"V3000" in payload:
                target.write_bytes(payload)
                return target
        except Exception:
            continue
    return None
