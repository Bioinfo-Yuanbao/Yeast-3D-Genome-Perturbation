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
| [06_deep_learning](06_deep_learning/) | Pretrained RNA-seq prediction from DNA sequence, with or without Hi-C |

Package dependencies are listed in [requirements.txt](requirements.txt) and [R_packages.txt](R_packages.txt).
Sequencing workflows use Trim Galore, Bowtie 2, HiC-Pro, SAMtools, Sambamba, STAR, RSEM, deepTools and HiCExplorer; SV calling uses SpeedSeq, DELLY and BCFtools.

## RNA-seq prediction

The `06_deep_learning` module contains the prediction script, model architectures and pretrained weights in `weights/`. Inference requires NumPy and PyTorch 2.3 or later.

DNA input is a one-hot NumPy array `(N, 16384, 4)` with channels ordered A, C, G, T. The Combined model also uses Hi-C diagonals `(N, 1024, 50)` and matrices `(N, 32, 32)`, prepared with the same 5-kb preprocessing used for training.

```bash
python 06_deep_learning/01_predict_rna.py --model no_hic \
  --sequences sequences.npy --output predictions_no_hic.npy

python 06_deep_learning/01_predict_rna.py --model combined \
  --sequences sequences.npy --diagonals hic_diagonals.npy \
  --matrices hic_matrices.npy --output predictions_combined.npy
```

Output has shape `(N, 1024, 1)` in the training target's signal scale. Each window is predicted independently, without averaging overlaps. For the Shuffled control, permute bases within the inserted regions of the DNA input, then use the No Hi-C model and its weights.
