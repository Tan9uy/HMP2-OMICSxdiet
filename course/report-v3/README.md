# Whole-grain recall and gut microbiome change in the HMP2 cohort

**MCXA0046 · AI in Health-Environment**

Version 3 · Manuscript for review · [Editable R Markdown](HMP2_Report_v3.Rmd) · [Reading copy](README.md)

<!-- Edit this Rmd, then run the knitr command at the end. README.md and figures are generated. -->



## 1. Introduction

Whole grains are a source of dietary fibre that gut microbes can ferment into short-chain fatty acids, including butyrate (Koh et al., 2016). Controlled changes in diet can alter the gut microbiome within days (David et al., 2014). In inflammatory bowel disease (IBD), interpreting this relationship is difficult because symptoms and treatment can influence both food choices and the microbial community.

Repeated dietary questionnaires offer a way to study this environmental exposure in everyday life. Their timing determines what they can capture. Two people with similar habitual intake may report different answers simply because one ate whole grains yesterday and the other ate them two days ago. Recall error adds further uncertainty (Freedman et al., 2011).

The IBD study of the Integrative Human Microbiome Project (HMP2) followed 132 participants for up to a year (Lloyd-Price et al., 2019). Repeated stool samples and dietary reports allowed us to compare intervals within each participant. This design limits the influence of stable differences between people, while leaving open the possibility of confounding by factors that change between visits.

Our primary objective was to determine whether changes in reported whole-grain recency coincided with changes in the relative abundance of common gut genera in Crohn’s disease (CD). We compared a change in dietary response with a repeated response from the same participant, conditional on the initial answer.

Three complementary questions motivated the remaining analyses. We assessed whether the later dietary report improved prediction of the microbial profile and whether microbial changes could identify a change in recall. We then used hierarchical Bayesian regression and Gaussian processes to estimate how much of the response was shared across diagnoses or among people with similar diets or microbiomes. Finally, we compared other foods, clinical adjustments and stool metabolites to identify hypotheses for independent replication.

## 2. Materials and Methods

### Study population and dietary exposure

We analysed HMP2 metadata, stool metagenomes and stool metabolomics in R. After verifying the three files by SHA-256, we linked each metagenome to its 21-item food questionnaire by kit. The 130 participants with metagenomes had CD, ulcerative colitis (UC) or no IBD (non-IBD).

We coded any reported whole-grain intake yesterday as Y. The remaining answers (O) covered intake two to seven days earlier or none in the past week. We paired consecutive receipt dates within a person, using receipt as a proxy for collection. We required one usable profile and a valid answer on each day, an increasing study week and a gap of 7–28 days. An unusable day broke the sequence.

**Table 1.** From assays to within-person matches. Participant counts use distinct people.


|Eligible observations   |  CD|  UC| Non-IBD| Total|
|:-----------------------|---:|---:|-------:|-----:|
|People with metagenomes |  65|  38|      27|   130|
|Metagenomic assays      | 750| 459|     429|  1638|
|Eligible intervals      | 497| 288|     274|  1059|
|People with intervals   |  52|  31|      27|   110|
|Matched intervals       | 351| 183|     236|   770|
|People with matches     |  35|  19|      22|    76|

### Within-person matching

We compared O to Y with O to O in the same person (29 people with CD) and Y to O with Y to Y (21 with CD). Each direction required a switch and a stable interval. The median interval in the matched CD sample was 14 days.



![Numbers of eligible and matched intervals in Crohn’s disease by initial and later answer.](figures/flow.png)

**Figure 1.** In CD, 15 people contributed to both comparisons. Of 465 distinct kits, 237 occurred in two intervals. We kept each participant’s observations together for inference and validation.

### Genus abundance and within-person contrasts

We expressed each genus as a share of the total abundance across 187 genera. Before using food answers, we retained 22 genera detected on at least 361 of 722 usable CD days. Both ends of a matched interval needed a positive panel total. We used the same panel for the other groups.

**A relative scale.** For each genus we took log₂ of its proportion plus 10⁻⁶ and subtracted the mean log₂ value across the panel (Gloor et al., 2017). A one-unit rise represents a doubling relative to the panel’s geometric mean after adding the offset. Absolute bacterial counts could still fall.

**Estimating the contrast.** We subtracted the earlier value from the later one. For each person and direction we took the mean change on switched intervals minus that on stable intervals. We then averaged equally across people. The primary CD analysis yielded 44 contrasts across 22 genera and two directions.

**Uncertainty.** We resampled participants 5,000 times. Alongside individual percentile intervals, we built a joint 95% band using the 95th percentile of the largest absolute standardised deviation across all 44 estimates in each draw. We also used 20,000 Bayesian bootstrap draws to assess plausible magnitudes (Rubin, 1981).

### Sensitivity analyses and covariate adjustment

We varied the offset (10⁻⁴), extended recall to three days or required negative antibiotic reports at both visits. For CD, UC, non-IBD and the pooled sample we compared four levels of adjustment. Each set of 44 contrasts had its own joint band.

L0 used the original changes. L1 accounted for batch, read depth and elapsed time. L2 added the number and net direction of changes in the other 20 answers, requiring at least 18 complete items. L3 required complete clinical data and added disease activity and changes in medication, symptoms or procedures with at least ten events. We refitted the adjustments in each bootstrap sample.

**Area under the curve (AUC).** For each person and starting answer, we compared all switched and stable changes. We scored a larger change towards Y or a smaller change away from Y as one, with half credit for ties. We averaged equally across person–direction pairs. A score of 0.5 means no ordering. We used 2,000 participant refits for joint bands across 22 genera per group.

### Machine learning and participant-level validation

We kept each participant’s visits in one fold to assess performance on new people (Topçuoğlu et al., 2020). For the reverse task the panel stayed fixed, so the results are conditional on that choice of genera.

### Prediction of the later microbial profile

Using 497 intervals from 52 people, we fitted ridge regression to each genus’s change in square-root proportion. Ridge limits overfitting by penalising large coefficients (Hoerl and Kennard, 1970).

**Table 2.** The updated model uses information available at the later visit.


|Model          |Information used to estimate the later profile                                                             |
|:--------------|:----------------------------------------------------------------------------------------------------------|
|Carry-forward  |Reuse the earlier profile for all 187 genera.                                                              |
|Baseline ridge |Earlier proportion of that genus on the square-root scale, elapsed weeks and earlier whole-grain category. |
|Updated ridge  |Baseline inputs plus indicators for switching towards yesterday or away from yesterday.                    |

We held out one of four participant folds at a time. Three inner folds selected a common penalty from 0.001, 0.01, 0.1 and 1. We estimated scaling on training data. We set negative predictions to zero and normalised the resulting vector to unit length.

We averaged squared Hellinger error within people, then across people. For uncertainty, we resampled people within folds 5,000 times with predictions fixed. The update measures concurrent information because it uses the later answer.

### Classification of whole-grain recall switches

We refitted L2 adjustments on training participants and classified switches from the 22 changes. We compared ridge (penalty 0.1), random forest and boosting (48 trees each) across four folds. AUC measures how often a switch ranks above a stable interval in the same person with the same starting answer. Four populations, three learners and three tasks (each direction and both together) gave 36 tests.

We refitted models on 999 simulated histories preserving the initial answer, transition counts and shared visits within each sequence. We used Holm correction for all 36 tests. We used 9,999 additional simulations to assess precision for UC ridge regression in the same sample.

### Hierarchical Bayesian regression and spatial modelling

We used hierarchical Bayesian regression to estimate shared and group-specific shifts across CD, UC and non-IBD participants (Gelman et al., 2012).

**Partial pooling.** For each genus, we modelled the six L2 estimates as Gaussian observations with mean α + a(g) + s[β + b(g)]. Here s is +1 towards Y and −1 away. The terms α and β describe the common level and direction of change. The terms a(g) and b(g) allow each group to differ. The model uses bootstrap covariances and inflates uncertainty for small groups.

All four components had zero-centred normal priors. We learned their scales across genera using half-normal priors of width one, a grid of 32 values per scale and 4,000 posterior draws. In 40 overlapping splits we trained on about 70% of each group. We compared squared error for held-out contrasts against separate group means and a prediction of zero.

**Spatial model.** We placed each person in two spaces using their mean corrected microbial profile or standardised mean food answers. After adjustment for group, age category and sex, a Gaussian process assigned pairs at distance d the correlation ρ exp(−d/ℓ). Here ρ is the share of variation linked to similarity and ℓ controls how fast correlation declines with distance (Rasmussen and Williams, 2006).

A uniform grid covered 100 values of ρ and 13 length scales. One pair of parameters described all 22 genera and both directions. The same kits defined similarity and response, so this analysis is descriptive.

### Other foods, clinical covariates and metabolomics

We screened 21 foods, requiring ten contributors per direction in each group or 15 for CD alone. We refitted L2 on the L3 sample to separate selection from clinical adjustment. For 892 complete intervals in 109 people, we related the number of food switches to Bray–Curtis dissimilarity, adjusting for time, batch and depth.

We analysed 546 stool metabolomics visits separately (median gap 57–69 days by group). For six metabolites we averaged within-person log₂ intensity differences between Y and O in each group and resampled participants 5,000 times.

## 3. Results

### Within-person associations with whole-grain recall

In CD, five of 44 individual 95% intervals excluded zero. All 44 simultaneous intervals included zero. Across contrasts, the median 95th percentile of the absolute shift in the Bayesian bootstrap corresponded to a 3.72-fold change. Extending recall to three days changed the sign of 16 estimates.

All 704 simultaneous intervals across the 16 overlapping sets included zero. At L2, 766 intervals from 76 people contributed to the rank analysis.



![Within-person rank scores for Blautia and Collinsella with individual and simultaneous intervals.](figures/rank.png)

**Figure 2.** Dark lines show individual 95% intervals. The wider bands account for 22 genera per group. All simultaneous bands include the neutral score of 0.5.

In CD, the *Blautia* contrasts were +1.05 log₂ units towards Y and −1.04 away. Its rank score was 0.661. Only three of 15 participants showed both signs in the unadjusted analysis. In UC, *Collinsella* showed the opposite ordering (0.292).

The mean *Collinsella* shift away from Y was +0.72 in CD, +1.96 in UC and +1.18 in non-IBD participants. The pooled estimate was +1.21 log₂ units (n = 50, individual 95% interval +0.35 to +2.15, simultaneous band −0.26 to +2.68).

### Prediction and classification performance



Baseline ridge reduced error by 3.83% versus carry-forward (95% interval 2.50 to 5.13%). The earlier profile and time alone gave 3.81%. Adding the later answer yielded −0.08% (−0.24 to +0.09%) and improved five of 25 partitions.

In UC, ridge classified switches with an AUC of 0.742 (raw p = 0.002, Holm p = 0.072). None of the 36 tests passed the 5% threshold after correction. Only 13 of 19 people had alternative histories. The additional 9,999 simulations gave raw p = 0.0036.

### Hierarchical estimates and spatial similarity



![Group estimates before and after hierarchical partial pooling for Blautia and Collinsella.](figures/pooling.png)

**Figure 3.** Diamonds show adjusted contrasts, dots posterior medians and bars 95% credible intervals.

In CD, the *Blautia* posterior medians were +0.11 towards Y and −0.10 away. In UC, the *Collinsella* median away from Y was +0.42 (95% credible interval −0.21 to +1.27), with an 89.8% probability of a positive shift. The shared component was +0.18 (−0.13 to +0.80).

Compared with predicting zero, separate group means increased squared error by 2.95%. Partial pooling reduced it by 0.21% and improved on zero in 27 of 40 splits.

**Table 3.** Share of variation linked to similarity (ρ), posterior median and 95% credible interval.


|Participants    |  Microbiome space|        Diet space|
|:---------------|-----------------:|-----------------:|
|CD (35)         | 0.15 [0.00, 0.73]| 0.10 [0.00, 0.74]|
|All groups (76) | 0.03 [0.00, 0.28]| 0.05 [0.00, 0.34]|

### Food comparisons and clinical adjustment

Whole grains ranked first for *Blautia* in CD (12 foods, AUC 0.661 vs 0.586 for fruit juice) and pooled *Collinsella* away from Y (six foods, +1.21 vs +0.27 for dairy). Adjusting separately for other foods gave 0.656 and +1.32.



![Pooled Collinsella contrast away from yesterday across four adjustment levels.](figures/clinical.png)

**Figure 4.** Pooled *Collinsella* shift away from Y. Restricting L2 to 679 clinical intervals raised the estimate from +1.21 to +1.56. Adding clinical covariates gave +1.70. The joint band included zero.

### Dietary changes and stool metabolites

In 26 non-IBD participants, three additional food switches corresponded to +0.032 Bray–Curtis units (95% interval +0.004 to +0.055). Two of 18 individual metabolite intervals excluded zero. Lactate and succinate were lower on Y than O visits in 15 non-IBD participants (−0.34 and −0.62 log₂ units).

In CD the butyrate Y/O ratio was 0.95 (0.61 to 1.37, n = 31). Among 20 participants with complete data on visits without reported antibiotics, the log₂ contrast was +0.56 before and +0.57 after adjustment.

## 4. Discussion

The earlier profile and elapsed time accounted for almost all the predictive gain in CD. Dietary interventions can alter the microbiome within days (David et al., 2014). A question focused on yesterday could miss a transient response during the typical 14 days between samples.

The *Blautia* rank in CD measures how often changes followed the expected direction. The pooled *Collinsella* mean also reflects the size of those changes. Partial pooling shrank the group means for both genera, and most of the increase in the clinical *Collinsella* estimate arose from restricting the sample. Both observations warrant caution given the number of comparisons.

Holding out participants prevented the models from recognising people seen in training. The UC result remained uncertain after correction for multiple tests. Additional simulations used the same people. Treatment trends could violate the assumption of equally likely histories given the transition counts.

The spatial model suggested little clustering across the panel. Its wide CD intervals allow stronger clustering, and it cannot isolate a spatial effect for either genus. The same kits informed distances and responses. Eligibility varied by food, and the stool data cannot identify which genera produced the metabolites.

## 5. Conclusion

Whole-grain recall added little to CD profile prediction. These observational data cannot establish a causal effect of eating whole grains. An independent cohort could test whether the *Blautia* rank score exceeds 0.5 in CD and whether the pooled *Collinsella* contrast is positive for Y to O versus Y to Y. We would prespecify both tests, use Holm correction at 5% and record portions, meal timing, medication and symptoms at stool collection.

## 6. References

David LA, Maurice CF, Carmody RN, et al. Diet rapidly and reproducibly alters the human gut microbiome. Nature 2014;505(7484):559–563. [doi:10.1038/nature12820](https://doi.org/10.1038/nature12820)

Freedman LS, Schatzkin A, Midthune D, Kipnis V. Dealing with dietary measurement error in nutritional cohort studies. Journal of the National Cancer Institute 2011;103(14):1086–1092. [doi:10.1093/jnci/djr189](https://doi.org/10.1093/jnci/djr189)

Gelman A, Hill J, Yajima M. Why we (usually) don’t have to worry about multiple comparisons. Journal of Research on Educational Effectiveness 2012;5(2):189–211. [doi:10.1080/19345747.2011.618213](https://doi.org/10.1080/19345747.2011.618213)

Gloor GB, Macklaim JM, Pawlowsky-Glahn V, Egozcue JJ. Microbiome datasets are compositional: and this is not optional. Frontiers in Microbiology 2017;8:2224. [doi:10.3389/fmicb.2017.02224](https://doi.org/10.3389/fmicb.2017.02224)

Hoerl AE, Kennard RW. Ridge regression: biased estimation for nonorthogonal problems. Technometrics 1970;12(1):55–67. [doi:10.1080/00401706.1970.10488634](https://doi.org/10.1080/00401706.1970.10488634)

Koh A, De Vadder F, Kovatcheva-Datchary P, Bäckhed F. From dietary fiber to host physiology: short-chain fatty acids as key bacterial metabolites. Cell 2016;165(6):1332–1345. [doi:10.1016/j.cell.2016.05.041](https://doi.org/10.1016/j.cell.2016.05.041)

Lloyd-Price J, Arze C, Ananthakrishnan AN, et al. Multi-omics of the gut microbial ecosystem in inflammatory bowel diseases. Nature 2019;569(7758):655–662. [doi:10.1038/s41586-019-1237-9](https://doi.org/10.1038/s41586-019-1237-9)

Rasmussen CE, Williams CKI. Gaussian Processes for Machine Learning. Cambridge, MA, MIT Press, 2006. Chapter 4, Covariance functions, pp. 79–104.

Rubin DB. The Bayesian bootstrap. The Annals of Statistics 1981;9(1):130–134. [doi:10.1214/aos/1176345338](https://doi.org/10.1214/aos/1176345338)

Topçuoğlu BD, Lesniak NA, Ruffin MT, Wiens J, Schloss PD. A framework for effective application of machine learning to microbiome-based classification problems. mBio 2020;11(3):e00434-20. [doi:10.1128/mBio.00434-20](https://doi.org/10.1128/mBio.00434-20)

---

<details>
<summary>Editing and reproducing the manuscript</summary>

Edit [HMP2_Report_v3.Rmd](HMP2_Report_v3.Rmd) in this directory. The report uses a small set of embedded aggregate results from the version 3 R analysis. It rebuilds the three tables and four figures without downloading raw data or refitting models. Keep any changes to the estimates consistent with the analysis and the surrounding text.

From this directory, regenerate the GitHub reading copy with R and knitr.

```sh
Rscript --vanilla -e 'knitr::knit("HMP2_Report_v3.Rmd", output = "README.md", quiet = TRUE)'
```

Commit the source, regenerated reading copy and any changed figures together. In a separate installation with R Markdown and Pandoc, `rmarkdown::render("HMP2_Report_v3.Rmd", output_format = "html_document")` produces an HTML copy.

[CD protocol and R code](https://github.com/pierrebaumierresearch/HMP2-OMICSxdiet/tree/05555ea1795856b6ac08f3db9f587bef170c1ef6/course) · [Exploratory models and corrections](https://github.com/pierrebaumierresearch/HMP2-OMICSxdiet/tree/e6f1d695caf08c4270cc3257bc0886ae4680e043/exploratory)

The middle estimate in the Figure 4 caption (+1.56) is a descriptive check. It uses the L2 covariates on the 679 intervals retained for L3.

</details>



<!-- These R chunks generate the four figures from aggregate results. -->
