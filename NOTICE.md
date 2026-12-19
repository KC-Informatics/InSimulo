# NOTICE & Third-Party Attributions — InSimulo v1.0

InSimulo
Copyright 2026 Tremayne Singh / KC Informatics (`https://kcinformatics.co.uk/body/`)

All original Rust, WebGPU/WGSL, JavaScript, HTML/CSS, and Python source code in this repository is licensed under the **Apache License, Version 2.0** (see `LICENSE`), unless a specific asset manifest states otherwise.

Third-party anatomical meshes, reference volumes, molecular structures, and published physiological parameter sources are licensed under their respective terms below and remain cleanly separated from the source-code license.

---

## Scientific data and software in this snapshot

The data are separate from the Apache grant for original code. Paths in the wider atlas attribution record refer to the full project. This science snapshot contains the embedded digestive routes, synthetic fixtures and numerical inputs. The full atlas bundles, acquisition pipeline and interactive web shell are separate.

- [Human Protein Atlas v26](https://www.proteinatlas.org/about/licence), consensus tissue RNA, rna_tissue_consensus.tsv, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Uhlén et al., Science (2015), https://doi.org/10.1126/science.1260419. Expression values were selected and mapped to tissues in human1_core.json and research_graph.json. The HPA notice identifies separate terms for third-party sources.
- [Human-GEM v2.1.1](https://github.com/SysBioChalmers/Human-GEM/tree/v2.1.1), [CC BY 4.0](https://github.com/SysBioChalmers/Human-GEM/blob/v2.1.1/LICENSE.md). Robinson et al., Science Signaling (2020), https://doi.org/10.1126/scisignal.aaz1482. Reaction identifiers and gene membership were cross-referenced for a capacity-limited surrogate. Additional references include Recon3D (Brunk et al., PMID 29457794).
- The original reference runs loaded interaction data from [OmniPath](https://omnipathdb.org/info), [CollecTRI](https://github.com/saezlab/CollecTRI#license) and other sources. This distribution omits the signed interactions from both networks. The optional local builder reads separately supplied tables under their original terms. The 35-edge bridge is omitted in both modes. No rights to separately obtained interaction data are granted here.
- The two embedded digestive cutaways in engine/crates/body-view/src/gi_peristalsis contain geometry adapted to the reference bodies and encoded for the viewer. [Part-level credits](Supplement/Geometry-credits.csv) list the 32 named parts, original sources, authors, URLs and input mesh checksums. These checksums identify the input meshes. They do not identify the derived binary files, whose checksums are in SHA256SUMS.txt.
- Kristen Browne and Heidi Schlehlein (2024), HuBMAP Human Reference Atlas, [female small intestine](https://doi.org/10.48539/HBM784.FBXB.245), [male small intestine](https://doi.org/10.48539/HBM789.XTDK.794), [female large intestine](https://doi.org/10.48539/HBM682.RSXX.965) and [male large intestine](https://doi.org/10.48539/HBM487.ZKSN.693). The 28 named intestinal components were adapted under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- Courtesy of the U.S. National Library of Medicine, [Visible Human Project](https://www.nlm.nih.gov/research/visible/visible_human.html). The oesophagus and stomach in each reference body were segmented from CT with TotalSegmentator 2.18.0 and adapted for the cutaway. These derivatives may differ from current NLM data. No NLM endorsement or warranty is implied. See [NLM terms](https://www.nlm.nih.gov/databases/download/terms_and_conditions.html).
- The supplementary study tables credit published measurements and archive-derived summary statistics. See Supplement/Methods.md and the individual study links in Table S1.
- Rust dependencies are listed with exact versions in engine/Cargo.lock and retain their individual terms. The regional brain atlas incorporates a reduced connectome from [neurolib](https://github.com/neurolib-dev/neurolib/tree/9b6b2b8f082c0cfa212f05576ead55bf23046d6f). Its original notice follows.

MIT License

Copyright (c) 2020 neurolib-dev

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

## Wider atlas credits

These acknowledgements describe the wider viewer. The part-level credits above identify the embedded cutaways in this package.

### HuBMAP Human Reference Atlas (HRA) 3D Reference Object Library (v1.10)
- **License:** Creative Commons Attribution 4.0 International (**CC BY 4.0**)
- **Attribution:** HuBMAP CCF 3D Reference Object Library (`https://humanatlas.io/3d-reference-library`), including the `asct-b-3d-models-crosswalk` v1.10 ontology table (CC BY 4.0).
- **Used in:** `female_ref` and `male_ref` organ meshes, skin envelopes, named vasculature, and anatomical ontology crosswalk.
- **Modifications:** Source coordinates translated along `+Y` so the lowest skin vertex rests at `y = 0.0 m`, decimated into multi-resolution LOD binaries (`lods.bin`), and packed into InSimulo asset bundles.

### U.S. National Library of Medicine (NLM) Visible Human Project (VHP)
- **License:** Public Domain under NLM Terms and Conditions (`https://www.nlm.nih.gov/databases/download/terms_and_conditions.html`, last reviewed May 21, 2019; `LicenseRef-US-NLM-VHP`).
- **Attribution:** **Courtesy of the U.S. National Library of Medicine** (Visible Human Project, Spitzer & Whitlock 2002).
- **Required Notices:** InSimulo is not affiliated with or endorsed by the U.S. National Library of Medicine. Redistributed derivatives of Visible Human Project data **may not be the most current available from NLM**, and are provided without warranty.
- **Used in:** Upstream source for HRA female/male donors and CT-derived skeletal/muscular reference volumes (`female_refct`, `male_refct`).

### BodyParts3D 4.0 (Database Center for Life Science, Japan)
- **License:** Creative Commons Attribution 4.0 International (**CC BY 4.0**), per DBCLS license specification updated 2025-02-27 (`https://dbarchive.biosciencedbc.jp/en/bodyparts3d/lic.html`).
  - *Historical note:* Pre-2025 BodyParts3D releases and some legacy summary links referenced Creative Commons Attribution-ShareAlike 2.1 Japan (`CC BY-SA 2.1 JP`). InSimulo v1.0 uses the 2025 BodyParts3D 4.0 archive (`isa_BP3D_4.0_obj_99.zip`, retrieved `2026-12-04`, SHA-256 `ac7d9ab0...`). The full mesh packs are outside this snapshot. The two embedded digestive routes described above are included.
- **Attribution:** **BodyParts3D, © The Database Center for Life Science licensed under CC Attribution 4.0 International.**
- **Modifications:** Converted from OBJ (`is-a` and `part-of` hierarchies) into InSimulo package format and registered to the reference body frame where applicable.

### Allen Human Brain Atlas & Partner Meshes (via HuBMAP HRA)
- **License:** **CC BY 4.0** (as distributed through HuBMAP HRA 3D Reference Object Library; Allen Institute for Brain Science).
- **Attribution:** Allen Institute for Brain Science (`3d-allen-*`), Stony Brook University (`3d-sbu-*`), and NIH (`3d-nih-*`) contributors via HuBMAP HRA.
- **Note:** The atlas brain mesh is shared across reference sexes and does not originate from the VHP donor crania.

### TotalSegmentator (Open Tasks)
- **License:** **Apache-2.0** (open tasks & weights only; non-commercial tasks are not used).
- **Attribution:** Wasserthal J, Breit H-C, Meyer MT, et al. *TotalSegmentator: Robust Segmentation of 104 Anatomic Structures in CT Images.* Radiology: Artificial Intelligence, 2023.

---

