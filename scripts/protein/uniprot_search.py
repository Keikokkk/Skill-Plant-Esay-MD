#!/usr/bin/env python3
"""UniProt & NCBI plant protein identity lookup and functional domain annotation extractor."""

from __future__ import annotations

import json
import ssl
import time
import urllib.parse
import urllib.request
from typing import Any

UNIPROT_BASE = "https://rest.uniprot.org"
NCBI_EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
VIRIDIPLANTAE_TAXID = "33090"

FEATURE_TYPES_OF_INTEREST = {
    "Active site",
    "Binding site",
    "Metal binding",
    "Site",
    "Domain",
    "Region",
    "Motif",
    "Transmembrane",
    "Transit peptide",
    "Signal",
    "Topological domain",
}


def _http_json(url: str, data: bytes | None = None, timeout: int = 30) -> Any:
    headers = {"User-Agent": "easy-MD/3.0", "Accept": "application/json"}
    if data is not None:
        headers["Content-Type"] = "application/x-www-form-urlencoded"
    req = urllib.request.Request(url, data=data, headers=headers, method="POST" if data else "GET")
    with urllib.request.urlopen(req, context=ssl.create_default_context(), timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8"))


def _http_text(url: str, timeout: int = 30) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "easy-MD/3.0"})
    with urllib.request.urlopen(req, context=ssl.create_default_context(), timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def parse_uniprot_entry(entry: dict[str, Any]) -> dict[str, Any]:
    accession = entry.get("primaryAccession", "")
    organism = entry.get("organism", {}).get("scientificName", "")
    lineage = entry.get("organism", {}).get("lineage", []) or []
    is_plant = "Viridiplantae" in lineage or "Streptophyta" in lineage

    genes: list[str] = []
    for g in entry.get("genes", []) or []:
        if g.get("geneName", {}).get("value"):
            genes.append(g["geneName"]["value"])
        for ol in g.get("orderedLocusNames", []) or []:
            if ol.get("value"):
                genes.append(ol["value"])
        for syn in g.get("synonyms", []) or []:
            if syn.get("value"):
                genes.append(syn["value"])

    protein_desc = (
        entry.get("proteinDescription", {})
        .get("recommendedName", {})
        .get("fullName", {})
        .get("value")
        or (entry.get("proteinDescription", {}).get("submissionNames") or [{}])[0]
        .get("fullName", {})
        .get("value")
        or accession
    )

    pdb_ids: list[str] = []
    for xref in entry.get("uniProtKBCrossReferences", []) or []:
        if xref.get("database") == "PDB" and xref.get("id"):
            pdb_ids.append(str(xref["id"]).upper())

    features: list[dict[str, Any]] = []
    active_or_binding_residues: list[int] = []
    transit_peptides: list[dict[str, Any]] = []
    for feat in entry.get("features", []) or []:
        ftype = feat.get("type", "")
        if ftype not in FEATURE_TYPES_OF_INTEREST:
            continue
        loc = feat.get("location", {}) or {}
        start = loc.get("start", {}).get("value")
        end = loc.get("end", {}).get("value")
        if start is None or end is None:
            continue
        desc = feat.get("description", "")
        lig_name = (feat.get("ligand", {}) or {}).get("name", "")
        label = f"{ftype}: {desc or lig_name}".strip(": ")
        rec = {
            "type": ftype,
            "start": int(start),
            "end": int(end),
            "description": desc,
            "ligand": lig_name,
            "label": label,
        }
        features.append(rec)
        if ftype in {"Active site", "Binding site", "Metal binding"}:
            active_or_binding_residues.extend(range(int(start), int(end) + 1))
        if ftype in {"Transit peptide", "Signal"}:
            transit_peptides.append(rec)

    sequence = entry.get("sequence", {}).get("value", "")
    return {
        "accession": accession,
        "gene_symbol": genes[0] if genes else accession,
        "gene_names": list(dict.fromkeys(genes)),
        "protein_name": protein_desc,
        "organism": organism,
        "is_plant": is_plant,
        "lineage": lineage,
        "pdb_ids": list(dict.fromkeys(pdb_ids)),
        "sequence": sequence,
        "sequence_length": len(sequence),
        "features": features,
        "active_or_binding_residues": sorted(set(active_or_binding_residues)),
        "transit_peptides": transit_peptides,
    }


def fetch_uniprot_by_accession(accession: str, timeout: int = 30) -> dict[str, Any]:
    url = f"{UNIPROT_BASE}/uniprotkb/{urllib.parse.quote(accession)}.json"
    return parse_uniprot_entry(_http_json(url, timeout=timeout))


def map_ncbi_to_uniprot(ncbi_id: str, timeout: int = 30) -> dict[str, Any] | None:
    """Use UniProt ID mapping API to resolve RefSeq Protein -> UniProtKB."""
    payload = urllib.parse.urlencode(
        {"from": "RefSeq_Protein", "to": "UniProtKB", "ids": ncbi_id}
    ).encode("utf-8")
    try:
        job = _http_json(f"{UNIPROT_BASE}/idmapping/run", data=payload, timeout=timeout)
        job_id = job.get("jobId")
        if not job_id:
            return None
        for _ in range(15):
            status = _http_json(f"{UNIPROT_BASE}/idmapping/status/{job_id}", timeout=timeout)
            if "results" in status:
                for item in status["results"]:
                    if item.get("to"):
                        return parse_uniprot_entry(item["to"])
                return None
            if status.get("jobStatus") in {"FINISHED", "ERROR"}:
                break
            time.sleep(1.5)
        res = _http_json(f"{UNIPROT_BASE}/idmapping/uniprotkb/results/{job_id}", timeout=timeout)
        for item in res.get("results", []) or []:
            if item.get("to"):
                return parse_uniprot_entry(item["to"])
    except Exception:
        return None
    return None


def fetch_ncbi_fasta(ncbi_id: str, timeout: int = 30) -> str | None:
    url = f"{NCBI_EFETCH}?db=protein&id={urllib.parse.quote(ncbi_id)}&rettype=fasta&retmode=text"
    try:
        text = _http_text(url, timeout=timeout).strip()
        return text if text.startswith(">") else None
    except Exception:
        return None


def search_uniprot_plant(
    query_term: str,
    *,
    organism_hint: str | None = None,
    size: int = 10,
    timeout: int = 30,
) -> list[dict[str, Any]]:
    """Search UniProtKB prioritizing Viridiplantae (taxid 33090) and reviewed entries."""
    queries = []
    if organism_hint:
        queries.append(f'({query_term}) AND (organism_name:"{organism_hint}")')
    queries.append(f"(gene:{query_term}) AND (taxonomy_id:{VIRIDIPLANTAE_TAXID})")
    queries.append(f"({query_term}) AND (taxonomy_id:{VIRIDIPLANTAE_TAXID})")
    queries.append(query_term)

    for q in queries:
        encoded = urllib.parse.urlencode({"query": q, "format": "json", "size": str(size)})
        url = f"{UNIPROT_BASE}/uniprotkb/search?{encoded}"
        try:
            data = _http_json(url, timeout=timeout)
            entries = data.get("results", []) or []
            if entries:
                parsed = [parse_uniprot_entry(e) for e in entries]
                # Prefer reviewed Swiss-Prot & exact gene/locus match & entries with PDBs
                q_up = query_term.upper()
                parsed.sort(
                    key=lambda r: (
                        int(r["is_plant"]),
                        int(any(g.upper() == q_up for g in r["gene_names"])),
                        int(bool(r["pdb_ids"])),
                        len(r["features"]),
                    ),
                    reverse=True,
                )
                return parsed
        except Exception:
            continue
    return []


def annotate_residue_domains(resnum: int, features: list[dict[str, Any]]) -> str:
    """Return concise functional domain/site annotation string for a residue number."""
    hits: list[str] = []
    for feat in features:
        if int(feat.get("start", -1)) <= resnum <= int(feat.get("end", -1)):
            hits.append(feat.get("label") or feat.get("type", ""))
    return "; ".join(dict.fromkeys(h for h in hits if h))
