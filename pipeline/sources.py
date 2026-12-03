"""
sources.py -- OpenPhageome 출처·라이선스·인용 (step6_release.py가 README, LICENSE.md, SOURCES.tsv, HF dataset card를 만든다)

라이선스 칸은 각 소스가 밝힌 것을 그대로 옮긴다. 명시된 라이선스를 찾지 못한 소스는 그렇다고 적는다.
값을 바꿀 때는 이 파일만 고치면 release 문서 전체에 반영된다.
"""

SOURCES = [
    {
        "source": "NCBI",
        "short": "NCBI: no restrictions (submitter rights may apply)",
        "name": "NCBI Virus (GenBank / RefSeq)",
        "used": "nucleotide-complete genomes of bacteriophage taxa (sequences + NCBI Virus metadata CSV), "
                "downloaded with the NCBI Datasets CLI",
        "url": "https://www.ncbi.nlm.nih.gov/labs/virus/",
        "retrieved": "2026-11-01",
        "license": "NCBI places no restrictions on the use or distribution of the data; some submitters may claim "
                   "patent, copyright or other rights in the data they submitted (NCBI Website and Data Usage Policies, "
                   "https://www.ncbi.nlm.nih.gov/home/about/policies/)",
        "cite": "Hatcher EL et al. (2017) Virus Variation Resource - improved response to emergent viral outbreaks. "
                "Nucleic Acids Res 45(D1):D482-D490. doi:10.1093/nar/gkw1065; "
                "O'Leary NA et al. (2024) Exploring and retrieving sequence and metadata for species across the tree of "
                "life with NCBI Datasets. Sci Data 11:732. doi:10.1038/s41597-024-03571-y",
    },
    {
        "source": "NCBI Taxonomy",
        "short": "NCBI: no restrictions",
        "name": "NCBI Taxonomy (taxdump)",
        "used": "taxdmp_2026-11-01 archive, for taxonomy ranks of NCBI and PhageScope records and host domains; "
                "current lineage re-fetched for 187 deleted species taxIds",
        "url": "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump_archive/",
        "retrieved": "2026-11-01",
        "license": "as NCBI above",
        "cite": "Schoch CL et al. (2020) NCBI Taxonomy: a comprehensive update on curation, resources and tools. "
                "Database baaa062. doi:10.1093/database/baaa062",
    },
    {
        "source": "OpenGenome2",
        "short": "Apache-2.0",
        "name": "OpenGenome2 (IMG/VR v4 phage sequences)",
        "used": "fasta/plasmids_phage/imgvr.fasta.gz (sequences)",
        "url": "https://huggingface.co/datasets/arcinstitute/opengenome2",
        "retrieved": "2026-07-30",
        "license": "Apache License 2.0 (dataset card of arcinstitute/opengenome2). Copy: licenses/Apache-2.0.txt. "
                   "Modifications by OpenPhageome: records were filtered, de-duplicated, re-identified (opg_id) and "
                   "combined with MetaVR metadata and other sources",
        "cite": "Brixi G et al. (2025) Genome modeling and design across all domains of life with Evo 2. bioRxiv "
                "doi:10.1101/2025.02.18.638918; Camargo AP et al. (2023) IMG/VR v4: an expanded database of uncultivated "
                "virus genomes within a framework of extensive functional, taxonomic, and ecological metadata. "
                "Nucleic Acids Res 51(D1):D733-D743. doi:10.1093/nar/gkac1037",
    },
    {
        "source": "OpenGenome2 (MetaVR metadata)",
        "short": "no explicit license found; MetaVR/JGI terms",
        "name": "MetaVR uvig.tsv",
        "used": "per-UViG metadata for the OpenGenome2 sequences: topology, completeness and its method, CheckV quality, "
                "ICTV taxonomy, host taxonomy and host method",
        "url": "https://meta-virome.org/Downloads",
        "retrieved": "2026-11",
        "license": "publicly available from MetaVR (JGI); we did not find an explicit license. Use is subject to the "
                   "MetaVR / JGI terms; please cite MetaVR",
        "cite": "Fiamenghi MB et al. (2026) Meta-virus resource (MetaVR): expanding the frontiers of viral diversity "
                "with 24 million uncultivated virus genomes. Nucleic Acids Res 54(D1):D801-D812. doi:10.1093/nar/gkaf1283",
    },
    {
        "source": "MGV",
        "short": "no explicit license found; cite",
        "name": "Metagenomic Gut Virus catalogue v1.0 (2021-07-08)",
        "used": "mgv_contigs.fna, mgv_contig_info.tsv, mgv_host_assignments.tsv",
        "url": "https://portal.nersc.gov/MGV/",
        "retrieved": "2026-11-01",
        "license": "publicly available from the NERSC portal; we did not find an explicit license. Please cite MGV",
        "cite": "Nayfach S et al. (2021) Metagenomic compendium of 189,680 DNA viruses from the human gut microbiome. "
                "Nat Microbiol 6:960-970. doi:10.1038/s41564-021-00928-6",
    },
    {
        "source": "GPD",
        "short": "no explicit license found; cite",
        "name": "Gut Phage Database",
        "used": "GPD_sequences.fa.gz, GPD_metadata.tsv",
        "url": "https://www.sanger.ac.uk/data/gut-phage-database/",
        "retrieved": "2026-11-01",
        "license": "publicly available from the Wellcome Sanger Institute; we did not find an explicit license. "
                   "Please cite GPD",
        "cite": "Camarillo-Guerrero LF et al. (2021) Massive expansion of human gut bacteriophage diversity. "
                "Cell 184(4):1098-1109.e9. doi:10.1016/j.cell.2021.01.029",
    },
    {
        "source": "PhageScope",
        "short": "MIT (GitHub repository)",
        "name": "PhageScope",
        "used": "all_phage_meta_data_v2.tsv and the sequence archives of 17 component databases (URPC, GOV2, OPD, OVD, "
                "GVD, IGVD, GSV, TYMEFLIES_Viral, ELGV, HPGC, BAPS, CHVD, UHGV, STV, SVD, VMGC, PhagesDB); "
                "TemPhD was downloaded but excluded",
        "url": "https://phagescope.deepomics.org",
        "retrieved": "2026-11-01",
        "license": "MIT License (license of the PhageScope GitHub repository, https://github.com/deepomicslab/PhageScope). "
                   "PhageScope aggregates other databases; please also cite the component database of each record "
                   "(sub_source column), as listed by PhageScope",
        "cite": "Wang RH, Yang S et al. (2024) PhageScope: a well-annotated bacteriophage database with automatic analyses "
                "and visualizations. Nucleic Acids Res 52(D1):D756-D761. doi:10.1093/nar/gkad979",
    },
]

TOOLS = [
    ("MMseqs2 (Linclust)", "Steinegger M, Söding J (2018) Clustering huge protein sequence sets in linear time. "
                           "Nat Commun 9:2542. doi:10.1038/s41467-018-04964-5"),
    ("minimap2", "Li H (2018) Minimap2: pairwise alignment for nucleotide sequences. Bioinformatics 34(18):3094-3100. "
                 "doi:10.1093/bioinformatics/bty191"),
    ("DuckDB", "Raasveldt M, Mühleisen H (2019) DuckDB: an embeddable analytical database. SIGMOD '19, 1981-1984. "
               "doi:10.1145/3299869.3320212"),
]

LICENSE_URL = {"CC-BY-4.0": " (https://creativecommons.org/licenses/by/4.0/)",
               "CC0-1.0": " (https://creativecommons.org/publicdomain/zero/1.0/)"}
COLS = ["source", "name", "used", "url", "retrieved", "short", "license", "cite"]


def sources_tsv():
    rows = ["\t".join(COLS)] + ["\t".join(s[c] for c in COLS) for s in SOURCES]
    return "\n".join(rows) + "\n"


def license_md(version, data_license, holder):
    src = "\n".join(f"| {s['name']} | {s['license']} |" for s in SOURCES)
    return f"""# OpenPhageome {version}: licenses and sources

## What OpenPhageome itself contributes
The curation, completeness flags, bacterial-virus basis, de-duplication groups, opg_id assignments, the tables'
structure and documentation are © {holder}, released under **{data_license}**{LICENSE_URL.get(data_license, "")}.
The pipeline and web code are released under the MIT License.

## What comes from the sources
Sequences and source metadata keep the terms of the database they came from. Each record's `source`
(and, for PhageScope, `sub_source`) column says where it came from.

| source | terms |
|---|---|
{src}

## Apache License 2.0 notice (OpenGenome2)
Sequences from OpenGenome2 (Arc Institute) are redistributed under the Apache License 2.0; a copy is in
`licenses/Apache-2.0.txt`. Changes made by OpenPhageome: records were filtered (prophage, completeness, taxonomy,
host), identical and near-identical sequences were grouped, records were given opg_id identifiers, and MetaVR and
other sources' metadata were attached. No warranty is given for these data.

## How to cite
Please cite OpenPhageome {version} and the source databases of the records you use (see SOURCES.tsv):

{chr(10).join(f"- {s['cite']}" for s in SOURCES)}

Software used: {"; ".join(f"{n}: {c}" for n, c in TOOLS)}
"""


def readme_section():
    rows = "\n".join(f"| {s['name']} | {s['retrieved']} | {s['short']} | {s['cite'].split(';')[0]} |"
                     for s in SOURCES)
    return f"""## Sources and licenses
Full terms, the Apache-2.0 notice and all citations are in `LICENSE.md`; a machine-readable table is `SOURCES.tsv`.

| source | retrieved | terms (short) | cite |
|---|---|---|---|
{rows}
"""


def hf_card(version, data_license, readme_body, repo):
    return f"""---
license: other
license_name: openphageome-mixed
license_link: https://huggingface.co/datasets/{repo}/blob/main/{version}/LICENSE.md
pretty_name: OpenPhageome
tags:
- biology
- genomics
- bacteriophage
- virus
- DNA
size_categories:
- 100K<n<1M
configs:
- config_name: genomes
  data_files: "{version}/complete/genomes.parquet"
- config_name: records
  data_files: "{version}/all/records.parquet"
---

> Data license: OpenPhageome's own contributions are {data_license}; sequences and source metadata keep each
> source's terms (see `{version}/LICENSE.md`). Files of each release are under `{version}/`.

{readme_body}"""
