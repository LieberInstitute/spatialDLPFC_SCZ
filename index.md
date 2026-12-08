# spatialDLPFC_SCZ



## Goal: Mapping spatially organized molecular and genetic signatures of schizophrenia across multiple scales in the human prefrontal cortex.

![Experimental Overview](./img/overview.png)  

## Study Design  

Molecular mechanisms underlying dorsolateral prefrontal cortex (dlPFC) dysfunction in schizophrenia (SCZ) are poorly understood. dlPFC cell types are spatially organized across the six layers into functional microcircuits, which regulate cognitive and emotional processes that are implicated in SCZ. While regional specificity across cortical layers and cell types has been demonstrated for some SCZ-linked genes, spatially-resolved transcriptomics (SRT) can more definitively map molecular associations of disease. We investigated spatial gene expression changes in the human dlPFC from neurotypical control (n=31) and SCZ (n=32) brain donors using the Visium platform with incorporation of immunostaining to label perineuronal nets, neurons and vasculature. SCZ-associated DEGs were then mapped across these labeled cellular microenvironments and cortical layers. Major transcriptional alterations were identified in synaptic and neuroimmune pathways, which we localized to neuropil and glia-enriched domains. Integrative analysis with bulk and single-cell RNA studies highlighted distinct roles for spatially-localized glial cell populations, and identified enrichment of novel DEGs in endothelial cells and microglia. These findings were supported by enrichment of SCZ genetic risk across similar domains, and association of laminae-specific transcription factors to SCZ risk variants. Cellular resolution SRT using Xenium extended laminar disease associations to spatially-organized cell types. The findings highlight unique advantages of SRT to identify novel SCZ-related biology, particularly for cellular populations and compartments that may be missed with alternative technologies. We provide data resources to enable sample-level visualization of the spatial transcriptomics data (Samui) and to explore SCZ-associated DEGs across spatial domains (iSEE-layer adjusted) and cellular microenvironments (iSEE-Neuropil, iSEE-Neuron, iSEE-vasculature, iSEE-PNNs).  

For the associated Xenium repository for this project, please visit [spatialDLPFC_SCZ_XENIUM](https://github.com/LieberInstitute/spatialDLPFC_SCZ_XENIUM).

## Interactive Websites

All of these interactive websites are powered by open source software,
namely:  

- 🔍 [`samui`](http://dx.doi.org/10.1017/S2633903X2300017X)  
- 👀 [`iSEE`](https://doi.org/10.12688%2Ff1000research.14966.1)  

We provide the following interactive websites, organized by dataset with
software labeled by emojis:  

- Visium (n = 63)
  - 🔍 [DLPFC SCZ Samui browser (N=63)](https://samuibrowser.com/from?url=data.libd.org%2Fsamuibrowser%2F&s=Br1092_NTC&s=Br2242_SCZ&s=Br5367_NTC&s=Br5639_NTC&s=Br6432_NTC&s=Br8537_SCZ&s=Br1113_NTC&s=Br2378_SCZ&s=Br5373_SCZ&s=Br5746_SCZ&s=Br6437_SCZ&s=Br8667_NTC&s=Br1139_SCZ&s=Br2421_SCZ&s=Br5395_NTC&s=Br5789_SCZ&s=Br6496_SCZ&s=Br8772_SCZ&s=Br1204_NTC&s=Br2470_SCZ&s=Br5400_NTC&s=Br5888_SCZ&s=Br6560_SCZ&s=Br1214_NTC&s=Br2627_SCZ&s=Br5436_NTC&s=Br5928_SCZ&s=Br8042_NTC&s=Br1526_SCZ&s=Br2719_NTC&s=Br5472_NTC&s=Br5931_NTC&s=Br8207_SCZ&s=Br1578_SCZ&s=Br2720_NTC&s=Br5573_SCZ&s=Br5973_SCZ&s=Br8218_NTC&s=Br1682_SCZ&s=Br5182_NTC&s=Br5588_SCZ&s=Br6032_SCZ&s=Br8325_NTC&s=Br1753_NTC&s=Br5224_SCZ&s=Br5590_SCZ&s=Br6257_NTC&s=Br8406_NTC&s=Br1923_SCZ&s=Br5228_NTC&s=Br5599_NTC&s=Br6297_NTC&s=Br8433_NTC&s=Br1958_SCZ&s=Br5276_NTC&s=Br5622_NTC&s=Br6369_SCZ&s=Br8492_NTC&s=Br2039_SCZ&s=Br5314_NTC&s=Br5636_SCZ&s=Br6389_NTC&s=Br8514_SCZ)
    -  Provides interactive spot-level visualization of Visium data.
- Pseudobulk and micro environment (n = 63)
  - 👀 [pseudobulked iSEE app](https://interactive.libd.org/spatialDLPFC_scz-spatial_domains/)
  - 👀 [Neuronal iSEE app](https://interactive.libd.org/spatialDLPFC_SCZ-neuronal/)
  - 👀 [Neuropil iSEE app](https://interactive.libd.org/spatialDLPFC_SCZ-neuropil/)
  - 👀 [PNN iSEE app](https://interactive.libd.org/spatialDLPFC_scz-PNN/)
  - 👀 [Vasc iSEE app](https://interactive.libd.org/spatialDLPFC_scz-vasc/)


## Data Access
To access R objects associated with apps for this project, please visit our public [globus endpoint](https://research.libd.org/globus/). All data, including raw FASTQ files and SpaceRanger processed data outputs, can be accessed via Gene Expression Omnibus (GEO) under accessions [GSE307403](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE307403) (Visium) and [GSE307404](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE307404) (Xenium).
Zenodo Archives for this project can be found at [10.5281/zenodo.18663825](https://doi.org/10.5281/zenodo.18663825) (Visium) and [10.5281/zenodo.19135970](https://doi.org/10.5281/zenodo.19135970) (Xenium). Project data was also uploaded to the National Institute of Mental Health Data Archive (NDA) and can be found at [10.15154/k6s8-2839](https://dx.doi.org/10.15154/k6s8-2839).  


For the GitHub repository for the Xenium portion of the project, please visit [https://github.com/LieberInstitute/spatialDLPFC_SCZ_XENIUM](https://github.com/LieberInstitute/spatialDLPFC_SCZ_XENIUM). 

## Background:  
[https://www.sciencedirect.com/science/article/pii/S092099641500002X?via%3Dihub](https://www.sciencedirect.com/science/article/pii/S092099641500002X?via%3Dihub)  
[https://www.frontiersin.org/articles/10.3389/fnmol.2018.00270/full](https://www.frontiersin.org/articles/10.3389/fnmol.2018.00270/full)  
[https://www.nature.com/articles/s41583-019-0196-3](https://www.nature.com/articles/s41583-019-0196-3)  
[https://pubmed.ncbi.nlm.nih.gov/34072323/](https://pubmed.ncbi.nlm.nih.gov/34072323/)  

## Contact

We value public questions, as they allow other users to learn from the
answers. If you have any questions, please ask them at
[LieberInstitute/spatialDLPFC_SCZ/issues](https://github.com/LieberInstitute/spatialDLPFC_SCZ/issues)
and refrain from emailing us. Thank you again for your interest in our
work!
