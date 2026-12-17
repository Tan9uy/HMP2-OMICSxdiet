# Whole-grain recall and gut microbiome change in the HMP2 cohort

**MCXA0046 · AI in Health-Environment**

Version 3 · Discussion draft · [Editable R Markdown](HMP2_Report_v3.Rmd) · [Reading copy](README.md)

<!-- Edit this Rmd, then run the knitr command at the end. README.md and figures are generated. -->



## 1. Introduction

### Can a single food question capture a microbial response?

A person who ate whole grains yesterday may have eaten them regularly for months. A person who last ate them two days ago may have a similar diet. Yet a questionnaire can place the two meals in different categories. We asked how much information that distinction carries about changes in the gut microbiome.

Whole grains provide fibre that gut microbes can ferment into short-chain fatty acids, including butyrate (Koh et al., 2016). Controlled changes in diet can alter microbial communities within days (David et al., 2014). In inflammatory bowel disease (IBD), symptoms and treatment may also affect both food choices and the microbiome. A dietary association can therefore have several explanations.

The IBD study of the Integrative Human Microbiome Project (HMP2) followed 132 people for up to a year (Lloyd-Price et al., 2019). Its repeated samples let us compare a person with themselves. The timing is challenging. In our primary Crohn’s disease (CD) analysis, the median interval between kits was 14 days, whereas the food question singled out yesterday. Recall error adds further uncertainty (Freedman et al., 2011).

### Four questions guide the analysis

**1. Association.** When a person changes their whole-grain answer, do gut genera change differently than when the same person repeats that answer?

**2. Prediction.** Does the later answer improve estimates of the microbial profile? Conversely, can machine learning recognise an answer switch from microbial changes?

**3. Shared responses.** Do responses recur across diagnoses, or among people with similar diets or microbiomes? We use two Bayesian models to examine these possibilities.

**4. Replication priorities.** Which genera warrant a new study once we consider other foods, clinical data and stool metabolites?

The primary comparison concerns whole-grain recall in CD. The wider analyses generate hypotheses for a separate cohort.

## 2. Materials and methods

### Cohort and dietary exposure

We verified three HMP2 files by SHA-256 and linked stool metagenomes to the 21-item food questionnaire by kit. We built intervals from metagenome dates independently of the metabolomics schedule. The 130 participants with metagenomes had CD, ulcerative colitis (UC) or no IBD (non-IBD).

We coded whole grains yesterday as Y (once, twice or more). O covers intake two to seven days earlier or none in the past week. We paired consecutive receipt dates within a person, using receipt as a proxy for collection. We required one usable profile and a valid answer on each day, an increasing study week and a gap of 7–28 days. An unusable day broke the sequence.

**Table 1.** From assays to within-person matches. Participant counts use distinct people.


|Eligible observations   |  CD|  UC| Non-IBD| Total|
|:-----------------------|---:|---:|-------:|-----:|
|People with metagenomes |  65|  38|      27|   130|
|Metagenomic assays      | 750| 459|     429|  1638|
|Eligible intervals      | 497| 288|     274|  1059|
|People with intervals   |  52|  31|      27|   110|
|Matched intervals       | 351| 183|     236|   770|
|People with matches     |  35|  19|      22|    76|

### Matching on the initial answer

We compared O to Y with O to O in the same person (29 people with CD), and Y to O with Y to Y (21 with CD). Each direction required both a switch and a stable interval. A switch describes recall timing and gives no measure of dose.



![Numbers of eligible and matched intervals in Crohn’s disease by initial and later answer.](figures/flow.png)

**Figure 1.** In CD, 15 people contributed to both comparisons. Of 465 distinct kits, 237 occurred in two intervals. We kept each participant’s observations together for inference and validation.

### Q1 · Measuring a change within the same person

We expressed each genus as a share of the total abundance across 187 genera. Before using food answers, we retained 22 genera detected on at least 361 of 722 usable CD days. Both ends of a matched interval needed a positive panel total. We used the same panel for the other groups.

**A relative scale.** For each genus we took log₂ of its proportion plus 10⁻⁶ and subtracted the mean log₂ value across the panel (Gloor et al., 2017). A one-unit rise represents a doubling relative to the panel’s geometric mean after adding the offset. Absolute bacterial counts could still fall.

**Estimating the contrast.** We subtracted the earlier value from the later one. For each person and direction we took the mean change on switched intervals minus that on stable intervals. We then averaged equally across people. The primary CD analysis yielded 44 contrasts across 22 genera and two directions.

**Uncertainty.** We resampled participants 5,000 times. Alongside individual percentile intervals, we built a joint 95% band using the 95th percentile of the largest absolute standardised deviation across all 44 estimates in each draw. We also used 20,000 Bayesian bootstrap draws to assess plausible magnitudes (Rubin, 1981).

#### How sensitive are the associations?

We varied the offset (10⁻⁴), extended recall to three days or required negative antibiotic reports at both visits. For CD, UC, non-IBD and the pooled sample we compared four levels of adjustment. Each set of 44 contrasts had its own joint band.

L0 used the original changes. L1 accounted for batch, read depth and elapsed time. L2 added the number and net direction of changes in the other 20 answers, requiring at least 18 complete items. L3 required complete clinical data and added disease activity and changes in medication, symptoms or procedures with at least ten events. We refitted the adjustments in each bootstrap sample.

**Area under the curve (AUC).** For each person and starting answer, we compared all switched and stable changes. We scored a larger change towards Y or a smaller change away from Y as one, with half credit for ties. We averaged equally across person–direction pairs. A score of 0.5 means no ordering. We used 2,000 participant refits for joint bands across 22 genera per group.

### Q2 · Can a model recover information in either direction?

We kept each participant’s visits in one fold to assess performance on new people (Topçuoğlu et al., 2020). For the reverse task the panel stayed fixed, so the results are conditional on that choice of genera.

#### Predicting a profile in Crohn’s disease

Using 497 intervals from 52 people, we fitted ridge regression to each genus’s change in square-root proportion. Ridge limits overfitting by penalising large coefficients (Hoerl and Kennard, 1970).

**Table 2.** The updated model uses information available at the later visit.


|Model          |Information used to estimate the later profile                                                             |
|:--------------|:----------------------------------------------------------------------------------------------------------|
|Carry-forward  |Reuse the earlier profile for all 187 genera.                                                              |
|Baseline ridge |Earlier proportion of that genus on the square-root scale, elapsed weeks and earlier whole-grain category. |
|Updated ridge  |Baseline inputs plus indicators for switching towards yesterday or away from yesterday.                    |

We held out one of four participant folds at a time. Three inner folds selected a common penalty from 0.001, 0.01, 0.1 and 1. We estimated scaling on training data. We set negative predictions to zero and normalised the resulting vector to unit length.

We averaged squared Hellinger error within people, then across people. For uncertainty, we resampled people within folds 5,000 times with predictions fixed. The update measures concurrent information because it uses the later answer.

#### Recognising a recall switch from microbial changes

We refitted L2 adjustments on training participants and classified switches from the 22 changes. We compared ridge (penalty 0.1), random forest and boosting (48 trees each) across four folds. AUC measures how often a switch ranks above a stable interval in the same person with the same starting answer. Four populations, three learners and three tasks (each direction and both together) gave 36 tests.

We refitted models on 999 simulated histories preserving the initial answer, transition counts and shared visits within each sequence. We used Holm correction for all 36 tests. The simulations assume equally likely histories given these constraints. Treatment or seasonal trends could violate this assumption.

### Q3 · Do people share a pattern of response?

A large mean shift in a small group might be a useful clue or simply an imprecise estimate. We used hierarchical Bayesian regression to learn how much information to share across CD, UC and non-IBD participants (Gelman et al., 2012).

**Partial pooling.** For each genus, we modelled the six L2 estimates as Gaussian observations with mean α + a(g) + s[β + b(g)]. Here s is +1 towards Y and −1 away. The terms α and β describe the common level and direction of change. The terms a(g) and b(g) allow each group to differ. The model uses bootstrap covariances and inflates uncertainty for small groups.

All four components had zero-centred normal priors. We learned their scales across genera using half-normal priors of width one, a grid of 32 values per scale and 4,000 posterior draws. In 40 overlapping splits we trained on about 70% of each group. We compared squared error for held-out contrasts against separate group means and a prediction of zero.

**Spatial model.** We placed each person in two spaces using their mean corrected microbial profile or standardised mean food answers. After adjustment for group, age category and sex, a Gaussian process assigned pairs at distance d the correlation ρ exp(−d/ℓ). Here ρ is the share of variation linked to similarity and ℓ controls how fast correlation declines with distance (Rasmussen and Williams, 2006).

A uniform grid covered 100 values of ρ and 13 length scales. One pair of parameters described all 22 genera and both directions. The same kits defined similarity and response, so this analysis is descriptive.

### Q4 · Checking specificity and metabolic context

We screened 21 foods. All-group analyses required ten people per direction in each group. Otherwise, CD alone qualified with 15 per direction. Across 892 intervals from 109 people with complete questionnaires, we also related the number of switches to Bray–Curtis dissimilarity of the whole community, accounting for time, batch and depth.

Metabolomics visits were farther apart (median 57–69 days by group). We therefore analysed 546 stool visits on their own calendar. For six metabolites we averaged within-person log₂ differences between Y and O in each group and resampled participants 5,000 times.

## 3. Results and concluding remarks

### Q1 · Two genera stood out, with substantial uncertainty

Five of 44 individual 95% intervals in CD excluded zero. All 44 joint intervals included zero. The data still allowed large changes. In the Bayesian bootstrap, the 95th percentile of the absolute shift corresponded to a 3.72-fold change for the median contrast. Extending recall to three days changed the sign of 16 estimates.

All 704 joint intervals in the 16 overlapping sets included zero. We then asked whether changes tended to follow a consistent direction across the 766 intervals from 76 people at L2.



![Within-person rank scores for Blautia and Collinsella with individual and simultaneous intervals.](figures/rank.png)

**Figure 2.** Dark lines show individual 95% intervals. All wider bands include the neutral score of 0.5 after accounting for 22 genera per group.

In CD, *Blautia* rose relative to stable intervals towards Y (+1.05 log₂ units) and fell away from Y (−1.04). Its rank score was 0.661. In the unadjusted analysis only three of 15 people showed both signs. In UC, *Collinsella* showed the opposite ordering (0.292).

### Q2 · The earlier profile carried most of the information



Baseline ridge reduced error by 3.83% versus carry-forward (95% interval 2.50 to 5.13%). The earlier profile and time alone gave 3.81%. Adding the new answer to baseline gave −0.08% (−0.24 to +0.09%) and helped in only five of 25 partitions.

In UC, ridge scored 0.742 AUC for switches (raw p = 0.002, Holm p = 0.072). None of the 36 tests passed the 5% threshold. Only 13 of 19 people had alternative histories. A further 9,999 simulations gave raw p = 0.0036 in the same people. This checks simulation precision without adding independent evidence.

### Q3 · How much evidence is shared across people?

The mean *Collinsella* shift away from Y was positive in each group. Estimates were +0.72 in CD, +1.96 in UC and +1.18 in non-IBD participants. The pooled mean for 50 people was +1.21 log₂ units. Its individual 95% interval was +0.35 to +2.15, but the joint band extended from −0.26 to +2.68.

#### Hierarchical estimates were smaller



![Group estimates before and after hierarchical partial pooling for Blautia and Collinsella.](figures/pooling.png)

**Figure 3.** Diamonds show adjusted group estimates. Dots and bars show posterior medians and 95% credible intervals after partial pooling.

For *Blautia* in CD the two posterior medians fell close to zero (+0.11 and −0.10). For *Collinsella* in UC, the estimate away from Y fell from +1.96 to +0.42 (95% credible interval −0.21 to +1.27). The posterior probability of a positive shift was 89.8%. The component shared across groups was +0.18 (−0.13 to +0.80). This differs from the direct pooled mean because it allows each group its own deviation.

Across 40 participant splits, separate group estimates increased squared error by 2.95% versus predicting zero. Partial pooling reduced error by 0.21% on average and improved on zero in 27 splits. The small gain limits its predictive value.

#### The spatial model found little clustering

**Table 3.** Share of variation linked to similarity (ρ), posterior median and 95% interval.


|Participants    |  Microbiome space|        Diet space|
|:---------------|-----------------:|-----------------:|
|CD (35)         | 0.15 [0.00, 0.73]| 0.10 [0.00, 0.74]|
|All groups (76) | 0.03 [0.00, 0.28]| 0.05 [0.00, 0.34]|

People with similar profiles or diets did not reliably show similar changes. The CD intervals still allow considerable clustering. The model describes the full panel, so it cannot establish a spatial effect for either genus.

### Q4 · Which observations justify a new study?

**Other foods.** Whole grains ranked first for the *Blautia* score among 12 eligible foods in CD (0.661 versus 0.586 for fruit juice) and for the pooled *Collinsella* shift away from Y among six foods (+1.21 versus +0.27 for dairy). Adjusting for each other food gave 0.656 and +1.32. Eligibility varied by food.



![Pooled Collinsella contrast away from yesterday across four adjustment levels.](figures/clinical.png)

**Figure 4.** Pooled *Collinsella* shift away from Y. Clinical adjustment retained 45 of 50 contributors. The joint 95% band (−0.007 to +3.410 log₂ units) still included zero.

**Clinical data.** Restricting L2 to the same 679 intervals as L3 raised the *Collinsella* estimate from +1.21 to +1.56. Adding the clinical variables increased it to +1.70. Most of the increase therefore occurred when the sample changed.

**Diet as a whole.** Among 26 non-IBD participants, three more food switches corresponded to +0.032 Bray–Curtis units (95% interval +0.004 to +0.055). This within-group result cannot establish a difference between diagnoses.

**Stool metabolites.** Only two of 18 individual 95% intervals excluded zero. In 15 non-IBD participants, lactate and succinate were lower on Y than O visits (−0.34 and −0.62 log₂ units). In CD the butyrate ratio was 0.95 (0.61 to 1.37, n = 31). Among 20 with complete data on antibiotic-negative visits, the contrast was +0.56 before and +0.57 log₂ units after adjustment. These data cannot identify microbial producers.

### Conclusion and two tests for an independent cohort

The new answer added little to CD profile prediction. Two hypotheses merit prospective tests. Does the *Blautia* rank score exceed 0.5 in CD? Is the pooled *Collinsella* shift positive for Y to O versus Y to Y?

We would prespecify both tests, use Holm correction at 5% and record portions, meal timing, medication and symptoms at stool collection. The current evidence cannot establish a causal effect of eating whole grains.

## 4. References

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

### Reviewing and rebuilding this draft

Edit [HMP2_Report_v3.Rmd](HMP2_Report_v3.Rmd) in this directory. The report uses a small set of embedded aggregate results from the version 3 R analysis. It rebuilds the three tables and four figures without downloading raw data or refitting models. Keep any changes to the estimates consistent with the analysis and the surrounding text.

From this directory, regenerate the GitHub reading copy with R and knitr.

```sh
Rscript --vanilla -e 'knitr::knit("HMP2_Report_v3.Rmd", output = "README.md", quiet = TRUE)'
```

Commit the source, regenerated reading copy and any changed figures together. In a separate installation with R Markdown and Pandoc, `rmarkdown::render("HMP2_Report_v3.Rmd", output_format = "html_document")` produces an HTML copy.

[CD protocol and R code](https://github.com/pierrebaumierresearch/HMP2-OMICSxdiet/tree/05555ea1795856b6ac08f3db9f587bef170c1ef6/course) · [Exploratory models and corrections](https://github.com/pierrebaumierresearch/HMP2-OMICSxdiet/tree/e6f1d695caf08c4270cc3257bc0886ae4680e043/exploratory)

The additional +1.56 estimate in Q4 comes from fitting L2 again on the same 679 eligible intervals as L3. In the version 3 analysis, we selected the L3 intervals, fitted the L2 covariates on them and compared the resulting pooled *Collinsella* mean with the L3 mean. That middle estimate is a descriptive check.



<!-- These R chunks generate the four figures from aggregate results. -->
