# Reference data — not in git

This folder holds ~171 MB of downloaded source data. It is **deliberately not tracked**: every file
is re-downloadable from a public source, and git is the wrong place for assembly FASTAs.

**To refill a fresh clone:**
```bash
python3 scripts/fetch_ref.py --check    # what is missing
python3 scripts/fetch_ref.py            # fetch it
```
That script pulls the 11 automatically fetchable sources — the NCBI assemblies, the UniProt
proteomes, the iIsor850 model and the Rao lab RNA-seq — and reports the rest. It has been checked
against this folder: the files it produces are byte-identical to the ones here.

The four sources it cannot fetch are journal supplements and Illinois Data Bank deposits, which
need a browser. The script names each one and where to get it. The table below is the full record.

| Folder | What it is | Source |
|---|---|---|
| `ncbi_rt/` | *R. toruloides* IFO 0880 assembly GCA_000988875.2 (genome, GFF, proteins) | NCBI Datasets |
| `ncbi_io/` | *I. orientalis* SD108 assembly GCA_000764455.1 (genome, GFF, proteins) | NCBI Datasets |
| `ncbi_yl/` | *Y. lipolytica* NRRL Y-64008 assembly GCA_029531965.1 | NCBI Datasets |
| `uniprot_rt/` | *R. toruloides* reference proteome UP000199069 (7,496 proteins) + cross-references | UniProt REST |
| `uniprot_io/` | *P. kudriavzevii* UP000249293 and *S. cerevisiae* UP000002311 proteomes | UniProt REST |
| `iisor850/` | iIsor850 genome-scale metabolic model (SBML) | `github.com/maranasgroup/iIsor_memote` |
| `li2026/` | Li et al. 2026 proteomics supplement (Rt and Yl) | journal supplementary files — PMID 40850368, doi:10.1016/j.ymben.2025.08.010 — free author manuscript at PMC12721721 |
| `rt88_growth/` | Jagtap/Rao RNA-seq counts and growth data | `github.com/raogroupuiuc/rt88_growth` |
| `zhao_sites/` | Xu et al. 2025 integration sites, Tables S2–S4 | Illinois Data Bank IDB-4854964 |
| `jagtap2021_idb/` | Jagtap 2021 supporting data | Illinois Data Bank |
| `shen2024/` | Shen 2024 source data: absolute and relative protein abundance for SD108, central-carbon flux | Illinois Data Bank [doi:10.13012/B2IDB-7981190_V1](https://doi.org/10.13012/B2IDB-7981190_V1), CC BY. Browser download only |
| `dubinkina2024/` | Dubinkina 2024 supplementary tables — Table S2 is the TPM matrix (5,142 genes x 123 samples, 27 of them SD108) | PMC10783018 supplementary files; PMID 38018981 |
| `cao2022_tal/` | Cao 2022 TAL target genes, primers, sgRNA sequences | journal supplementary files |
| `mooney2026/` | rtRBA supplementary data. `SCvsRT.xlsx` sheet `rt-genes` is the one we use: 1,114 Rt genes with names, KOG functional categories and *S. cerevisiae* orthologue IDs. Also the measured-flux tables, kept for later. | [github.com/maranasgroup/rtRBA](https://github.com/maranasgroup/rtRBA), MIT licence. Paper PMID 41338332, paywalled and not needed |
| `mooney2026/cog_functional_categories.tab` | the one-letter COG/KOG category codes and what each means, so `K` is turned into "Transcription" by a published table and not from memory | NCBI, `ftp.ncbi.nlm.nih.gov/pub/COG/COG2020/data/fun-20.tab` |
| `pkrba/` | `iPickudri866.json`, the updated SD108 genome-scale model that supersedes iIsor850 (868 genes against 852) | [github.com/maranasgroup/pkRBA](https://github.com/maranasgroup/pkRBA), pushed 8 Dec 2026. No publication known |

Three things worth knowing before re-downloading:

- **SD108's own UniProt proteome (UP000029867) has been withdrawn** and returns no entries. That is
  why annotation comes from a related *P. kudriavzevii* strain instead.
- **The UniProt entries for the JGI/NCBI Rt gene models were deleted** ("not part of a reference
  proteome"). The live proteome UP000199069 is a *different assembly* of the same strain, which is
  why Rt UniProt links are made by sequence matching rather than by looking up an accession.
- **The KOG categories are not Mooney's work.** They are JGI Mycocosm annotation carried in that
  paper's gene table; the word "KOG" does not appear in the paper. The gene comments say so. A
  JGI download of the IFO0880 annotation would cover all 8,490 genes instead of the 969 reachable
  this way, and `ref/dubinkina2024/.../Functional_Annotations/KOG/` shows the format it arrives in.

`scripts/rbh_pair.py` needs DIAMOND (`brew install diamond`). The Pathway Tools build steps need
the server; see `BUILD-SD108.md` and `FINAL-BUILD-IFO0880.md`.
