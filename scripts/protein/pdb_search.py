#!/usr/bin/env python3
"""RCSB PDB & dynamic AlphaFold DB retrieval + mmCIF/PDB normalization via gemmi."""

from __future__ import annotations

import json
import ssl
import urllib.request
from pathlib import Path
from typing import Any

import gemmi

RCSB_SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
RCSB_GRAPHQL_URL = "https://data.rcsb.org/graphql"
RCSB_DOWNLOAD_URL = "https://files.rcsb.org/download"
PDBE_API_URL = "https://www.ebi.ac.uk/pdbe/api/pdb/entry"
PDBE_DOWNLOAD_URL = "https://www.ebi.ac.uk/pdbe/entry-files/download"
AF_API_URL = "https://alphafold.ebi.ac.uk/api/prediction"


def _http_json(url: str, payload: dict[str, Any] | None = None, timeout: int = 30) -> Any:
    data = json.dumps(payload).encode("utf-8") if payload is not None else None
    req = urllib.request.Request(
        url,
        data=data,
        headers={"Content-Type": "application/json", "User-Agent": "easy-MD/3.0"},
        method="POST" if data else "GET",
    )
    with urllib.request.urlopen(req, context=ssl.create_default_context(), timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8"))


def _http_bytes(url: str, timeout: int = 60) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": "easy-MD/3.0"})
    with urllib.request.urlopen(req, context=ssl.create_default_context(), timeout=timeout) as resp:
        return resp.read()


def search_rcsb_pdb_ids(term: str, *, plant_only: bool = True, rows: int = 15, timeout: int = 30) -> list[str]:
    text_node = {"type": "terminal", "service": "full_text", "parameters": {"value": term}}
    if plant_only:
        query: dict[str, Any] = {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                text_node,
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entity_source_organism.taxonomy_lineage.id",
                        "operator": "exact_match",
                        "value": "33090",
                    },
                },
            ],
        }
    else:
        query = text_node
    payload = {
        "query": query,
        "return_type": "entry",
        "request_options": {
            "paginate": {"start": 0, "rows": rows},
            "sort": [{"sort_by": "score", "direction": "desc"}],
        },
    }
    try:
        res = _http_json(RCSB_SEARCH_URL, payload=payload, timeout=timeout)
        return list(dict.fromkeys(item["identifier"].upper() for item in res.get("result_set", [])))
    except Exception:
        return []


def _enrich_via_pdbe(pdb_ids: list[str], timeout: int = 20) -> dict[str, dict[str, Any]]:
    """Fast wwPDB EBI/PDBe mirror fallback when data.rcsb.org times out."""
    from concurrent.futures import ThreadPoolExecutor

    def _fetch_one(pid: str) -> tuple[str, dict[str, Any] | None]:
        low = pid.lower()
        try:
            summ = (_http_json(f"{PDBE_API_URL}/summary/{low}", timeout=timeout).get(low) or [{}])[0]
            mols = _http_json(f"{PDBE_API_URL}/molecules/{low}", timeout=timeout).get(low) or []
            try:
                expt = (_http_json(f"{PDBE_API_URL}/experiment/{low}", timeout=timeout).get(low) or [{}])[0]
            except Exception:
                expt = {}
            orgs: set[str] = set()
            chains: set[str] = set()
            ligands: set[str] = set()
            max_seq = 0
            muts = 0
            for m in mols:
                mtype = str(m.get("molecule_type", "")).lower()
                if "polypeptide" in mtype:
                    chains.update(m.get("in_chains") or [])
                    seq = str(m.get("sequence") or "")
                    max_seq = max(max_seq, len(seq))
                    if m.get("mutation_flag"):
                        muts += 1
                    for src in m.get("source") or []:
                        if src.get("organism_scientific_name"):
                            orgs.add(str(src["organism_scientific_name"]))
                elif "bound" in mtype:
                    for cc in m.get("chem_comp_ids") or []:
                        ligands.add(str(cc).upper())
            methods = summ.get("experimental_method") or []
            res_list = expt.get("resolution") if expt.get("resolution") is not None else summ.get("resolution")
            if isinstance(res_list, list):
                res = float(res_list[0]) if res_list and res_list[0] is not None else None
            elif res_list is not None:
                res = float(res_list)
            else:
                res = None
            return pid.upper(), {
                "pdb_id": pid.upper(),
                "title": summ.get("title", ""),
                "method": "; ".join(methods),
                "resolution": res,
                "deposit_date": summ.get("deposition_date", ""),
                "organisms": sorted(orgs),
                "organism": "; ".join(sorted(orgs)),
                "chains": sorted(chains),
                "uniprot_ids": [],
                "gene_names": [],
                "ligands": sorted(ligands),
                "seq_length": max_seq,
                "mutation_count": muts,
            }
        except Exception:
            return pid.upper(), None

    out: dict[str, dict[str, Any]] = {}
    with ThreadPoolExecutor(max_workers=min(6, max(1, len(pdb_ids)))) as pool:
        for pid, rec in pool.map(_fetch_one, pdb_ids):
            if rec:
                out[pid] = rec
    return out


def enrich_rcsb_entries(pdb_ids: list[str], timeout: int = 30) -> dict[str, dict[str, Any]]:
    if not pdb_ids:
        return {}
    query = """
    query PlantDockEntries($ids: [String!]!) {
      entries(entry_ids: $ids) {
        rcsb_id
        exptl { method }
        struct { title }
        rcsb_accession_info { deposit_date }
        rcsb_entry_info {
          resolution_combined
          polymer_entity_count
        }
        polymer_entities {
          entity_poly { pdbx_seq_one_letter_code_can }
          rcsb_polymer_entity_container_identifiers { auth_asym_ids uniprot_ids }
          rcsb_entity_source_organism {
            ncbi_scientific_name
            ncbi_taxonomy_id
            rcsb_gene_name { value }
          }
          rcsb_polymer_entity {
            pdbx_description
            rcsb_polymer_entity_feature_summary { type count }
          }
        }
        nonpolymer_entities {
          nonpolymer_comp { chem_comp { id name } }
        }
      }
    }
    """
    try:
        resp = _http_json(
            RCSB_GRAPHQL_URL,
            payload={"query": query, "variables": {"ids": [p.upper() for p in pdb_ids]}},
            timeout=min(10, timeout),
        )
    except Exception:
        return _enrich_via_pdbe(pdb_ids, timeout=timeout)
    entries: dict[str, dict[str, Any]] = {}
    for raw in (resp.get("data") or {}).get("entries") or []:
        if not raw:
            continue
        pdb_id = str(raw.get("rcsb_id", "")).upper()
        methods = [m.get("method", "") for m in (raw.get("exptl") or []) if m.get("method")]
        res_vals = (raw.get("rcsb_entry_info") or {}).get("resolution_combined") or []
        resolution = float(res_vals[0]) if res_vals and res_vals[0] is not None else None
        organisms: set[str] = set()
        chains: set[str] = set()
        uniprot_ids: set[str] = set()
        gene_names: set[str] = set()
        max_seq_len = 0
        mutation_count = 0
        for poly in raw.get("polymer_entities") or []:
            seq = (poly.get("entity_poly") or {}).get("pdbx_seq_one_letter_code_can") or ""
            max_seq_len = max(max_seq_len, len(seq.replace("\n", "")))
            cid = poly.get("rcsb_polymer_entity_container_identifiers") or {}
            chains.update(cid.get("auth_asym_ids") or [])
            uniprot_ids.update(cid.get("uniprot_ids") or [])
            for src in poly.get("rcsb_entity_source_organism") or []:
                if src.get("ncbi_scientific_name"):
                    organisms.add(str(src["ncbi_scientific_name"]))
                for gn in src.get("rcsb_gene_name") or []:
                    if gn.get("value"):
                        gene_names.add(str(gn["value"]).upper())
            for fsum in (poly.get("rcsb_polymer_entity") or {}).get("rcsb_polymer_entity_feature_summary") or []:
                if str(fsum.get("type", "")).upper() == "MUTATION":
                    mutation_count += int(fsum.get("count") or 0)
        ligands = sorted(
            {
                str(((np.get("nonpolymer_comp") or {}).get("chem_comp") or {}).get("id", "")).upper()
                for np in (raw.get("nonpolymer_entities") or [])
                if ((np.get("nonpolymer_comp") or {}).get("chem_comp") or {}).get("id")
            }
        )
        entries[pdb_id] = {
            "pdb_id": pdb_id,
            "title": (raw.get("struct") or {}).get("title", ""),
            "method": "; ".join(methods),
            "resolution": resolution,
            "deposit_date": (raw.get("rcsb_accession_info") or {}).get("deposit_date", ""),
            "organisms": sorted(organisms),
            "organism": "; ".join(sorted(organisms)),
            "chains": sorted(chains),
            "uniprot_ids": sorted(uniprot_ids),
            "gene_names": sorted(gene_names),
            "ligands": ligands,
            "seq_length": max_seq_len,
            "mutation_count": mutation_count,
        }
    return entries


def download_rcsb_structure(pdb_id: str, output_dir: str | Path, timeout: int = 60) -> Path:
    """Download PDB or mmCIF from RCSB with automatic PDBe EBI mirror failover."""
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    pid = pdb_id.upper()
    low = pdb_id.lower()
    for url, ext in (
        (f"{RCSB_DOWNLOAD_URL}/{pid}.pdb", ".pdb"),
        (f"{PDBE_DOWNLOAD_URL}/pdb{low}.ent", ".pdb"),
        (f"{RCSB_DOWNLOAD_URL}/{pid}.cif", ".cif"),
        (f"{PDBE_DOWNLOAD_URL}/{low}.cif", ".cif"),
    ):
        try:
            payload = _http_bytes(url, timeout=timeout)
            if ext == ".pdb" and payload.startswith((b"HEADER", b"TITLE", b"ATOM", b"REMARK", b"CRYST1")):
                target = out_dir / f"{pid}.pdb"
                target.write_bytes(payload)
                return target
            if ext == ".cif" and b"data_" in payload[:200]:
                target = out_dir / f"{pid}.cif"
                target.write_bytes(payload)
                return target
        except Exception:
            continue
    raise RuntimeError(f"Failed to download PDB/mmCIF for {pid} from both RCSB and PDBe mirrors.")


def fetch_alphafold_model(uniprot_id: str, output_dir: str | Path, timeout: int = 60) -> dict[str, Any] | None:
    """Dynamically query AlphaFold DB API (never hardcode model version) and download structure."""
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    url = f"{AF_API_URL}/{uniprot_id.upper()}"
    try:
        items = _http_json(url, timeout=timeout)
    except Exception:
        return None
    if not isinstance(items, list) or not items:
        return None
    rec = items[0]
    pdb_url = rec.get("pdbUrl")
    cif_url = rec.get("cifUrl")
    entry_id = rec.get("entryId") or f"AF-{uniprot_id.upper()}-F1"
    target_url = pdb_url or cif_url
    if not target_url:
        return None
    ext = ".pdb" if target_url.endswith(".pdb") else ".cif"
    target = out_dir / f"{entry_id}{ext}"
    target.write_bytes(_http_bytes(target_url, timeout=timeout))
    return {
        "entry_id": entry_id,
        "path": str(target),
        "url": target_url,
        "model_version": rec.get("latestVersion"),
        "global_plddt": rec.get("globalMetricValue"),
        "organism": rec.get("organismScientificName"),
        "uniprot_id": uniprot_id.upper(),
    }


def ensure_pdb_format(source_path: str | Path, target_pdb: str | Path) -> tuple[Path, dict[str, Any]]:
    """Convert .cif/.mmcif to clean PDB via gemmi (or copy .pdb) and inspect pLDDT stats."""
    src = Path(source_path).resolve()
    dst = Path(target_pdb).resolve()
    dst.parent.mkdir(parents=True, exist_ok=True)
    struct = gemmi.read_structure(str(src))
    struct.setup_entities()

    # Collect per-residue CA B-factors (equals pLDDT for AlphaFold/ESMFold/Boltz/Chai)
    ca_bfactors: list[float] = []
    for chain in struct[0]:
        for res in chain:
            ca = res.find_atom("CA", "*")
            if ca is not None:
                ca_bfactors.append(float(ca.b_iso))

    if src.suffix.lower() in {".cif", ".mmcif"}:
        # Ensure single-char chain IDs for legacy PDB compatibility
        used_chains: set[str] = set()
        alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"
        for chain in struct[0]:
            if len(chain.name) != 1 or chain.name in used_chains:
                for ch in alphabet:
                    if ch not in used_chains:
                        chain.name = ch
                        break
            used_chains.add(chain.name)
        struct.write_pdb(str(dst))
    else:
        dst.write_bytes(src.read_bytes())

    mean_bf = round(sum(ca_bfactors) / len(ca_bfactors), 2) if ca_bfactors else None
    is_af_like = bool(
        "AF-" in src.name.upper()
        or "ALPHAFOLD" in src.name.upper()
        or "BOLTZ" in src.name.upper()
        or "COLABFOLD" in src.name.upper()
        or (mean_bf is not None and all(0.0 <= b <= 100.0 for b in ca_bfactors) and mean_bf > 45.0)
    )
    return dst, {"source_format": src.suffix.lower().lstrip("."), "mean_ca_bfactor": mean_bf, "n_ca_residues": len(ca_bfactors), "is_af_like": is_af_like}
