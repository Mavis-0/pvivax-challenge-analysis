# Blood transcript response to a controlled *Plasmodium vivax* challenge: a paired re-analysis

A small re-analysis of a public dataset (GEO [GSE67469](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67469); Rojas-Peña et al., *PLoS Negl Trop Dis* 2015). It began as a course project (PABIO 536, University of Washington, spring 2025) that compared two time points with GEO2R. In November 2026 I redid the analysis in R so that each volunteer serves as their own control, and added three questions.

## Data

- 16 volunteers (7 malaria-naive, 9 previously exposed) infected with *P. vivax* in a controlled challenge.
- Whole blood at six time points: pre-challenge (PRE), days 5, 7 and 9, diagnosis (DX), and month 4. 86 samples.
- 92 transcripts measured on a nanoscale RT-qPCR panel. This is not RNA-seq: nothing outside the panel can be seen.

## Questions and results

| Question | Method | Result |
|---|---|---|
| What changes between PRE and DX? | limma, unpaired vs volunteer as a blocking factor; BH-FDR < 0.05 | 26 transcripts unpaired, 37 paired. Interferon-response genes (IRF7, SERPING1, EPSTI1) rise. |
| When does the response appear? | All six time points in one model, each compared with PRE | 0 transcripts on days 5, 7, 9 and at month 4; 47 at DX. |
| Does prior exposure change the response? | Interaction: (DX − PRE) in naive vs pre-exposed | 0 transcripts. Only 5–6 diagnosis samples per group, so power is low. |
| Can an expression score identify infection in an unseen person? | Leave-one-subject-out: genes and scaling from the other 15 volunteers only | AUC 0.86 for DX vs PRE (permutation p = 0.001); 0.56–0.66 on days 5–9. |

The first three results agree with the original publication. The score confirms infection at diagnosis but does not detect it earlier.

![Response score over the challenge](results/fig2_score_timecourse.png)

## Limitations

- 92 preselected transcripts and 16 people; estimates are uncertain.
- No external cohort to validate the score, and no comparison with other causes of fever, so specificity is unknown.
- "No change detected before diagnosis" holds for this panel and sample size; it does not show there is no response.

## Reproduce

```bash
Rscript 01_analysis.R data/GSE67469_series_matrix.txt.gz data/GSE67469_annotation.txt results
```

Requires R with `limma` and `ggplot2`. `data/` holds the series matrix as downloaded from GEO and a three-column table that maps probe IDs to gene symbols. Outputs: three figures and four tables in `results/`, plus `summary.txt`.
