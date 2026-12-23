# Plant Protein Selection, Cofactors & Validation Criteria

## 1. Plant Protein Structure Cascade

1. **Local `.pdb` / `.cif`** (highest priority; preserves AlphaFold3 / Boltz / ColabFold pLDDT in B-factor column).
2. **RCSB PDB (Plant-Specialized Scorer)**:
   - Exact species match (`+4`) or Viridiplantae (`+2`); non-plant penalized unless explicitly selected.
   - X-ray or Cryo-EM ≤ 2.0 Å (`+3`), ≤ 2.5 Å (`+2`), ≤ 3.0 Å (`+1`); Cryo-EM is NOT penalized (essential for plant transmembrane transporters and photoreceptor complexes).
   - Co-crystal relevant ligand (`+4`), intact cofactor (`+2`), sequence coverage ≥ 80% (`+2`), catalytic-site mutation (`-2`).
3. **AlphaFold DB (Dynamic API)**:
   - Query `https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}` to resolve the current `pdbUrl`/`cifUrl` dynamically.
   - Extract full-length and pocket-local mean pLDDT; warn in red if pocket pLDDT < 70, block confident interpretation if < 50.
4. **Tier-3 Non-Model Plant Fallback**:
   - Export clean `.fasta`, advise checking chloroplast/mitochondrial transit peptides (TargetP 2.0 / DeepLoc 2.0), and recommend AlphaFold3 Server (supports co-folding with HEM/Mg2+/NADP+) or ColabFold.

## 2. Plant Cofactor & Subcellular pH Guidance

- Retain catalytic cofactors (`HEM`, `FAD`, `FMN`, `NAD/NAP/NDP`, `UDP/UDG/U2G`, `SAM/SAH`, `COA/ACO`, `ATP/ADP`, `AKG`, `PLP`, `TPP`, `ASC`, `CLA`, `FES/SF4`) and pocket-proximal metals (`MG`, `ZN`, `MN`, `FE`, `CU`, `CA`).
- **Conflict check**: If the docked ligand itself mimics a cofactor (e.g., docking a UDP-sugar analog into a UGT), explicitly exclude `UDP`/`UDG` via `--drop-cofactors UDP,UDG`.
- **Subcellular pH presets**: `cytosol` (7.4), `stroma` (8.0), `vacuole` (5.5), `apoplast` (5.5).

## 3. Four-Tier Pocket Strategy

1. **Tier 1 (Co-crystal native ligand)** + automatic `spyrmsd` in-place redocking validation (`RMSD < 2.0 Å` PASS; `2.0–3.0 Å` BORDERLINE; `≥ 3.0 Å` FAIL).
2. **Tier 2 (UniProt Active/Binding/Metal site annotations)** when no co-crystal ligand is present.
3. **Tier 3 (P2Rank 2.5 + fpocket cross-check)**: Use `-c alphafold` automatically on AlphaFold structures; report Top-3 candidate pockets with P2Rank probability, fpocket druggability/volume, pocket mean pLDDT, and UniProt domain overlap.
4. **Tier 4 (Explicitly approved blind / multi-pocket scan)**: Never run silently.

## 4. Scientific Boundaries

- Vina affinity is a noncovalent rigid-receptor scoring estimate, not experimental Kd/Ki or in vivo efficacy.
- Plant natural products (saponins, glycosides, anthocyanins) frequently exceed Lipinski Rule of 5; record descriptors for information only without filtering.
- Always pair high-priority docking hits with MD/MM-GBSA and wet-lab validation (site-directed mutagenesis, MST/BLI/ITC, *Nicotiana benthamiana* transient expression, or enzymatic assays).
