# PanExplorer_workflow

# About

This workflow is a snakemake worklow that can be run in the backend of the PanExplorer web application.

**Homepage:** [https://panexplorer.southgreen.fr/](https://panexplorer.southgreen.fr/)

It allows to perform a pan-genome analysis using published and annotated bacteria genomes, using different tools that can be invoked: Roary, PGAP, PanACoTA.

It provides a presence/absence matrix of genes, an UpsetR Diagram for synthetizing the matrix information and a COG assignation summary for each strain.


## Citation

[https://doi.org/10.1093/bioinformatics/btac504](https://doi.org/10.1093/bioinformatics/btac504)

## Authors

* Alexis Dereeper (IRD)

## Prerequisites - Tool dependencies

Using a singularity container, the only dependency you will need is **singularity**.

This singularity image (panexplorer.sif) already contains all dependencies required for running the workflow:

- Snakemake
- Roary
- PGAP
- Panaroo
- Panacota
- Minigraph/cactus
- PanGenome Graph Builder (PGGB)
- ncbi-blast+ (version BLAST 2.4.0+)
- R (version 4.2.0) and following packages:
  - optparse : ``install.packages("optparse")``
  - dendextend : ``install.packages("dendextend")``
  - svglite : ``install.packages("svglite")``
  - heatmaply : ``install.packages("heatmaply")``
  - gplots : ``install.packages("gplots")``
  - UpSetR : ``install.packages("UpSetR")``

## Install

1- Git clone

```
git clone https://github.com/SouthGreenPlatform/PanExplorer_workflow.git
```

2- Define the PANEX_PATH environnement variable

```
cd PanExplorer_workflow
export PANEX_PATH=/usr/local/bin/PanExplorer_workflow;
```

3- Get the singularity container

```
singularity pull docker://dereeper/panexplorer_workflow:v2
```


## Prepare your list of genomes to be analyzed

Edit the configuration file config.yaml to list the Genbank identifiers of complete assembled and annotated genomes.
```
#########################################################
# Complete one of the following input data
# Remove the other lines if not needed
#########################################################

# Genbank accessions of assembly accession (GCA, GCF)
ids:
  - GCA_001042775.1
  - GCA_001021915.1
  - GCA_022406815.1

# Path of genbank files
input_genbanks:
  - data/GCA_001518895.1.gb
  - data/GCA_001746615.1.gb
  - data/GCA_003382895.1.gb

# Path of GFF3 files including the sequences (##FASTA section), instead of genbank files
# Only applied when using the PanACoTA or PGGB workflows starting from GFF (Snakefile_gff_*)
input_gffs:
  - data/strainA.gff3
  - data/strainB.gff3

# Input genomes as fasta and annotation files in GFF format
# Only applied when using Orthofinder or PGGB workflows, starting from fasta and GFF
# To be used preferentially for eukaryotes
input_genomes:
  "MSU7":
    "fasta": "/share/banks/Oryza/sativa/japonica/MSU7/all.con"
    "gff3": "/share/banks/Oryza/sativa/japonica/MSU7/all.gff3"
    "name": "MSU7"
  "kitaake":
    "fasta": "/share/banks/Oryza/sativa/japonica/kitaake/Oryza_sativa_japonica_Kitaake.assembly.fna"
    "gff3": "/share/banks/Oryza/sativa/japonica/kitaake/Oryza_sativa_japonica_Kitaake.gff3"
    "name": "kitaake"
  "nivara":
    "fasta": "/share/banks/Oryza/nivara/Oryza_nivara.assembly.fna"
    "gff3": "/share/banks/Oryza/nivara/Oryza_nivara.gff3"
    "name": "nivara"

identity: 80

# roary param
generate_core_genes_alignment: False
```

It's best not to mix NCBI genomes with your own annotated genomes, to avoid biaises due to annotation method/software. Keep an homogeneous annotation procedure to feed the workflow.

## Run the workflow

**For prokaryotes**

Creating a pangenome using Roary

```
singularity exec panexplorer_workflow_v2.sif snakemake --cores 1 -s $PANEX_PATH/Snakemake_files/Snakefile_wget_roary_heatmap_upset_COG
```

Creating a pangenome using PanACoTA

```
singularity exec panexplorer_workflow_v2.sif snakemake --cores 1 -s $PANEX_PATH/Snakemake_files/Snakefile_wget_panacota_heatmap_upset_COG
```

Creating a pangenome graph using Minigraph/Cactus and derived pangenes matrix

```
singularity exec panexplorer_workflow_v2.sif snakemake --cores 1 -s $PANEX_PATH/Snakemake_files/Snakefile_wget_cactus_heatmap_upset_COG
```

Creating a pangenome graph using PanGenomeGraph Builder (PGGB) and derived pangenes matrix

```
singularity exec panexplorer_workflow_v2.sif snakemake --cores 1 -s $PANEX_PATH/Snakemake_files/Snakefile_wget_pggb_heatmap_upset_COG
```

**For prokaryotes, starting from GFF3 files including the sequences**

The genomes can be given as GFF3 files that embed their sequences in a `##FASTA` section (Prokka, Bakta, NCBI...), with the key `input_gffs` of config.yaml, instead of genbank files:

```
input_gffs:
  - data/strainA.gff3
  - data/strainB.gff3.gz
```

The sample name is the file name without `.gff`/`.gff3`/`.gz`. The organism/strain name is taken from the description of the first FASTA sequence (NCBI-like headers), otherwise from the `strain`/`isolate` attributes of the GFF `region` line, otherwise the sample name. It can be given explicitly (and a separate FASTA file if the GFF has no `##FASTA` section):

```
input_gffs:
  strainA:
    gff: data/strainA.gff3
    name: "Xanthomonas oryzae pv. oryzae PXO83"
    fasta: data/strainA.fasta   # optional
```

Each GFF3 is converted into a genbank file (`Python/gff2genbank.py`: CDS translated with the genetic code 11 or the `transl_table` attribute, pseudogenes excluded, COG/KEGG identifiers of the attributes kept for the COG step), then all the following steps are identical to the genbank workflows. A GFF3 file can also be the concatenation of several GFF3 files ending with the `##FASTA` section (e.g. mettannotator outputs: main annotation, CRISPRCasFinder, pseudofinder...): CDS present in several parts are kept once, and the complementary annotations (CRISPR arrays, pseudogene candidates, etc.) are kept in the genbank file as `misc_feature` with a `/note`, without changing the proteins nor the COG/KEGG assignment. Partial coordinates (`<1`, `>360531`) are accepted. `ids` and `input_genbanks` can be used in the same config.yaml.

Creating a pangenome using PanACoTA from GFF3 files

```
singularity exec panexplorer_workflow_v2.sif snakemake --cores 1 -s $PANEX_PATH/Snakemake_files/Snakefile_gff_panacota_heatmap_upset_COG
```

Creating a pangenome graph using PGGB from GFF3 files

```
singularity exec panexplorer_workflow_v2.sif snakemake --cores 1 -s $PANEX_PATH/Snakemake_files/Snakefile_gff_pggb_heatmap_upset_COG
```

**Presence/absence of other genomic elements in the pangenome graph (PGGB workflows of prokaryotes)**

Besides the genes, the PGGB workflows of prokaryotes (`Snakefile_wget_pggb_heatmap_upset_COG`, `Snakefile_gff_pggb_heatmap_upset_COG`) build presence/absence matrices of other genomic elements (defense systems, prophages, TAL effectors...), with the same principle as the genes: the elements are projected on the paths of their genome in the graph (`Perl/CreateGenePathsFromGFA.pl`), and two elements of different genomes are grouped when they overlap on the graph segments over more than 20% of their length (`Perl/GeneratePAVfromBed.pl`).

The elements are those predicted by [mettannotator](https://github.com/EBI-Metagenomics/mettannotator), the annotation pipeline of prokaryotic genomes of EMBL-EBI. Besides the genes (Prokka or Bakta), mettannotator runs specialised tools on each genome (DefenseFinder for the anti-phage defense systems, CRISPRCasFinder for the CRISPR arrays, pseudofinder for the pseudogene candidates, and others) and writes their predictions as GFF3 features. When the mettannotator GFF3 files (concatenation of the GFF3 of each tool, with the `##FASTA` section) are given as input (`input_gffs`), `Python/gff2genbank.py` keeps these predictions in the genbank files as `misc_feature`, with a `/note` storing:
- the type of the element (column 3 of the GFF3), e.g. `Defense system`, `Antidefense system`, `gene`;
- the tool and its version in brackets (column 2 of the GFF3), e.g. `[DefenseFinder:3.0.0]`;
- the attributes of the GFF3 line as `key: value`, e.g. `type: NADP; subtype: NARP2`.

e.g. `/note="Antidefense system [DefenseFinder:3.0.0]; type: NADP; subtype: NARP2"`. These notes are then read to select the elements of each category. By default, two categories are computed from the DefenseFinder predictions:
- `defense_systems`: the defense (and anti-defense) systems, named by subtype, e.g. `/note="Antidefense system [DefenseFinder:3.0.0]; type: NADP; subtype: NARP2"`
- `defense_genes`: the genes of these systems, named by gene_name, e.g. `/note="gene [DefenseFinder:3.0.0]; gene_name: narp2_nampt; hit_status: mandatory"`

Native genbank features (e.g. `repeat_region` with `/rpt_family="CRISPR"`) can also be selected.

Other categories can be defined with the key `feature_pav` of config.yaml (see the commented example in config.yaml). Outputs, for each category, in `outputs/features/`:
- `<category>_pav_matrix.tsv`: one line per group of elements, with its label(s), the number of genomes and elements, and the element identifiers in each genome
- `<category>_pav_01matrix.tsv`: same matrix in 0/1
- `<category>_counts.tsv`: number of elements of each label per genome (simple count, without the graph)
- `<category>/<sample>.tsv`: coordinates and description of the elements of each genome
- `features_pav.json`: all the categories gathered in a single file, the output read by the PanExplorer application (`Python/compile_feature_outputs.py`): genome order, parameters of each category, groups of elements with their identifiers in each genome, counts per label and genome, coordinates and description of the elements

In the Galaxy tool (`PanExplorer.xml`), the user only checks the categories to compute (by default the two DefenseFinder categories; none checked disables the function). The selection rules (regular expressions on the type and the tool, attribute naming the elements) are predefined in `Perl/generateConfig.pl`, which writes them in the key `feature_pav` of config.yaml (5th argument: JSON of the parameters of the tool). Adding a category to the Galaxy tool = one entry in `%FEATURE_PRESETS` of `Perl/generateConfig.pl` + one option of the parameter `feature_categories` in `PanExplorer.xml`. `features_pav.json` is the Galaxy output.

**For eukaryotes**

Creating a pangenome using Orthofinder

```
singularity exec panexplorer_workflow_v2.sif snakemake --cores 1 -s $PANEX_PATH/Snakemake_files/Snakefile_orthofinder_heatmap_upset
```

For running the workflow using Docker:

```
sudo pull dereeper/panexplorer_workflow:v2
sudo docker run -v $(pwd):/workflow -w /workflow  dereeper/panexplorer_workflow:v2 snakemake --cores 1 -s $PANEX_PATH/Snakemake_files/Snakefile_wget_roary_heatmap_upset_COG
```

## Graphical outputs

In all cases, you should a new directory named "outputs" containing all output files.

In case of a pangenome graph analysis with PGGB, you will obtain vizualizations of the graph (using ODGI)

* **2D graph visualization** : outputs/pggb_out/all_genomes.fa.lay.draw.png

 <img src="images/all_genomes.fa.lay.draw.png" align="center" width="40%" style="display: block; margin: auto;"/>

* **1D graph visualization** : outputs/pggb_out/all_genomes.fa.og.viz_multiqc.png

 <img src="images/all_genomes.fa.og.viz_multiqc.png" align="center" width="90%" style="display: block; margin: auto;"/>


In all cases, it also includes:

* **ANI (Average Nucleotide Identity)** : outputs/fastani.out.svg

The heatmap chart generated from distances calculated based on the ANI values. 
ANI values are calcultaed using FastANI software.

 <img src="images/fastani.out.svg" align="center" width="90%" style="display: block; margin: auto;"/>
 
* **Presence/absence matrix of accessory genes**: outputs/heatmap.svg.complete.new.svg

Both gene clusters and samples have been ordered using a Hierarchical Clustering.
 
 <img src="images/heatmap.svg.complete.new.svg" align="center" width="90%" style="display: block; margin: auto;"/>

* **Upset plot**: outputs/upsetr.svg

An Upset plot is an alternative to the Venn Diagram used to deal with more than 3 sets.
The total size of each set is represented on the left barplot.
Every possible intersection is represented by the bottom plot, and their occurence is shown on the top barplot.
Each row corresponds to a possible intersection: the filled-in cells show which set is part of an intersection.

 <img src="images/upsetr.svg" align="center" width="90%" style="display: block; margin: auto;"/>

* **Rarefaction curve**: outputs/rarefaction_curves.svg

The rarefaction curve (computed by micropan R package) is the cumulative number of gene clusters we can observe as more and more genomes are being considered.

 <img src="images/rarefaction_curves.svg" align="center" width="70%" style="display: block; margin: auto;"/>
 

## License

GNU General Public GPLv3 License
