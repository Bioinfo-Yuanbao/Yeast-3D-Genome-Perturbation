# TAD-like chromatin analysis

Analysis code for DPS-based identification of TAD-like chromatin domains and their responses to sequence perturbations in *Saccharomyces cerevisiae*.

| Directory | Analysis |
|---|---|
| [00_raw_sequencing_processing](00_raw_sequencing_processing/) | Reference preparation and Hi-C, RNA-seq, ATAC-seq and WGS processing |
| [01_DPS_domain_identification](01_DPS_domain_identification/) | DPS calculation and domain and boundary identification |
| [02_algorithm_robustness](02_algorithm_robustness/) | Read downsampling, cumulative noise, additive intensity offsets and resolution sensitivity |
| [03_TF_weighting_and_classification](03_TF_weighting_and_classification/) | TF weighting, weight evaluation, and boundary and domain classification |
| [04_SV_calling_and_comparison](04_SV_calling_and_comparison/) | SpeedSeq and DELLY calling, SV statistics, caller concordance and loxP enrichment |
| [05_insertion_sliding_windows](05_insertion_sliding_windows/) | Insertion-flanking Hi-C, RNA and ATAC sliding-window analyses |

Package dependencies are listed in [requirements.txt](requirements.txt) and [R_packages.txt](R_packages.txt).
Sequencing workflows use Trim Galore, Bowtie 2, HiC-Pro, SAMtools, Sambamba, STAR, RSEM, deepTools and HiCExplorer; SV calling uses SpeedSeq, DELLY and BCFtools.
