# GCF and experiment project checks

[Back to main index](README.md) · [92 project pairs](project_pairs.tsv) · [Experiment checks](experiment_links.tsv)

The v1.15 review covered 20 assemblies with candidate sequencing records. Across 22 projects, 313 unique experiments yielded 978 assembly–experiment links. Several assemblies can share a name and link to one experiment. Counts use distinct experiment accessions.

- **Same registered sample**  [GCF_964259905.1](md/GCF_964259905.1.md) shares SAMEA114263484 with three RNA-seq experiments. BioSample lists both projects. The library and sample names differ, so the physical batch remains unconfirmed.
- **Strain-level association**  The other 19 assemblies link to 310 unique experiments. Project IDs and BioSamples differ between the assemblies and experiments. No evidence establishes these experiments as the original sequencing for these GCF versions.
- **Assembly accessions**  All 20 NCBI Datasets reports agree with the original GCF version, paired GCA, project and sample IDs. A reverse lookup returned no assemblies for 21 experiment projects. PRJEB70412 returned 55 records including pairs. None matched the target GCF or its paired GCA.
- **Evidence scope**  Reviewers compared project IDs and BioSamples in NCBI SRA and ENA records and checked BioProject text for strain names, ignoring case and spaces. A project may contain multiple strains or derivatives. Different accessions may refer to the same deposited strain. A shared accession cannot establish that the same extract was used. The review excluded reference genomes used only for alignment.

|GCF|Strain|Assembly project|Experiment projects|Unique experiments|Experiments sharing the BioSample|Conclusion|
|---|---|---|---:|---:|---:|---|
|[GCF_000007325.1](md/GCF_000007325.1.md)|ATCC 25586|PRJNA295|7|70|0|Strain-level association only|
|[GCF_000153625.3](md/GCF_000153625.3.md)|ATCC 10953|PRJNA17261|3|24|0|Strain-level association only|
|[GCF_000158215.3](md/GCF_000158215.3.md)|2_1_31|PRJNA32473|1|18|0|Strain-level association only|
|[GCF_000158275.2](md/GCF_000158275.2.md)|7_1|PRJNA32483|2|27|0|Strain-level association only|
|[GCF_000162235.2](md/GCF_000162235.2.md)|3_1_36A2|PRJNA38357|2|36|0|Strain-level association only|
|[GCF_000178895.1](md/GCF_000178895.1.md)|ATCC 23726|PRJNA31471|10|111|0|Strain-level association only|
|[GCF_000273625.1](md/GCF_000273625.1.md)|7_1|PRJNA32483|2|27|0|Strain-level association only|
|[GCF_003019295.1](md/GCF_003019295.1.md)|ATCC 25586|PRJNA433545|7|70|0|Strain-level association only|
|[GCF_003019755.1](md/GCF_003019755.1.md)|2_1_31|PRJNA433545|1|18|0|Strain-level association only|
|[GCF_003019785.1](md/GCF_003019785.1.md)|ATCC 23726|PRJNA433545|10|111|0|Strain-level association only|
|[GCF_037889015.1](md/GCF_037889015.1.md)|SB010|PRJNA549513|1|15|0|Strain-level association only|
|[GCF_037889115.1](md/GCF_037889115.1.md)|KCOM3764|PRJNA549513|1|9|0|Strain-level association only|
|[GCF_037900345.1](md/GCF_037900345.1.md)|ATCC 25586|PRJNA549513|7|70|0|Strain-level association only|
|[GCF_037900625.1](md/GCF_037900625.1.md)|ATCC 10953|PRJNA549513|3|24|0|Strain-level association only|
|[GCF_050233995.1](md/GCF_050233995.1.md)|ATCC 23726|PRJNA549513|10|111|0|Strain-level association only|
|[GCF_050920715.1](md/GCF_050920715.1.md)|ATCC 25586|PRJNA1044226|7|70|0|Strain-level association only|
|[GCF_050920725.1](md/GCF_050920725.1.md)|ATCC 10953|PRJNA1051802|3|24|0|Strain-level association only|
|[GCF_056333145.1](md/GCF_056333145.1.md)|ATCC 25586|PRJNA1437796|7|70|0|Strain-level association only|
|[GCF_964259905.1](md/GCF_964259905.1.md)|Unknown|PRJEB64565|1|3|3|Same registered sample across projects|
|[GCF_964642115.1](md/GCF_964642115.1.md)|ATCC 25586|PRJEB82993|7|70|0|Strain-level association only|
