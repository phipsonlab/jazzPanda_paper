# R1-M1: intercept test on Xenium human breast cancer, replicate 1

## Question
Does adding an intercept change which cluster each gene is assigned to, and is
the change for the better?

## Why replicate 1 alone
The published breast result is a two-sample fit. Its model already has one
indicator column per sample, forced into the final glm, which acts as a
per-sample baseline. A one-sample fit has no such term, so it is the case where
the intercept question matters.

## Models
| Name | Lasso | Final glm |
| --- | --- | --- |
| `published` | no intercept | no intercept |
| `glm_intercept` | no intercept | intercept |
| `both_intercept` | intercept | intercept |

Each is fitted with the background vectors (`.bg`: `probe` and `codeword`, as
published) and without them (`.nobg`). The intercept is never a candidate for
the top cluster. All models use the same cross-validation folds per gene, seed
589, 10 folds, 40 x 40 square bins, 280 genes, 9 clusters.

## What is measured
1. **Ranking.** Genes whose top cluster is the same as under `published`.
2. **Calls.** Genes assigned, and genes that are NoSig because the lasso kept
   nothing, nothing was significant, or a background vector ranked first.
3. **Background.** Genes where a background vector is significant, and where it
   ranks first.
4. **Cell-level reference.** Genes whose top cluster is the cluster with the
   highest mean count per cell. A rough outside check, not a gold standard.
5. **Real-data null.** Each negative-control probe treated as a gene, with the
   other control family as the only background vector. Any cluster call is a
   false positive.
6. **Intercept.** Its size, and how often it is positive and significant.

## How to read the result
- Top clusters barely change and the null calls do not drop: the intercept adds
  nothing; keep the published model and state the choice.
- Top clusters change and agreement with the cell-level reference falls: the
  intercept hurts the ranking.
- Null calls drop sharply with little change to real genes: the intercept is
  worth a closer look on the simulation.

## Run
From the repo root:

    JAZZPANDA_DATA=<folder holding Xenium_human_breast_samples/> \
      Rscript revision/R1-M1/R1-M1_01_build_rep1_vectors.R
    Rscript revision/R1-M1/R1-M1_02_intercept_test.R

Step 1 reads the raw sample 1 transcripts and checks the rebuilt vectors
against rows 1:1600 of the published vector list. Step 2 first checks that the
copied fit with no intercept equals `jazzPanda::lasso_markers`, and stops if
not. Both run on a laptop.

## Other datasets: background vectors (cluster)
CosMx healthy liver, CosMx liver cancer and MERSCOPE breast cancer are
one-sample fits whose background vectors were not kept. Rebuild them on the
cluster, from the repo root:

    sbatch revision/R1-M1/R1-M1_03_build_background_vectors.sh

It needs `data/dataset_computational_complexity/*_vector_lst.Rds` for the three
datasets and writes `results/R1-M1_background_<dataset>.Rds` (under 1 MB
each): the pooled background as published, plus one vector per control probe.
Copy those three files back to run the intercept test on these datasets.

## Outputs (`results/`)
- `R1-M1_summary.csv`: one row per model.
- `R1-M1_null_probe_summary.csv`: the real-data null.
- `R1-M1_top_cluster_by_model.csv`: one row per gene.
- `R1-M1_glm_terms_long.csv`: every glm term for every gene and model.
- `R1-M1_0?_sessionInfo.txt`: seed and package versions.
