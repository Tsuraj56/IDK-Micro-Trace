# Related-work search (plan Phase 7; audit finding A1-F32)

Date of search: 2026-11-23. Searcher: T-7.2 worker. Purpose: find prior work that forecasts faecal calprotectin (FC) or IBD flares from longitudinal microbiome data, especially on IBDMDB/HMP2, to position the introduction.

## Access limits (stated honestly)
- PubMed and PMC pages returned a cookie/browser-check page to the fetch tool, and Google Scholar was not queried directly. The search therefore used (a) a general web search tool and (b) the Europe PMC REST search API (ebi.ac.uk/europepmc), which indexes MEDLINE/PubMed records and returns title and abstract text. Abstracts of all included papers were read through Europe PMC or the web fetch tool; no paper is cited from a search snippet alone.
- Raw Europe PMC result lists (first 100 records per query) are saved at `.orchestrator/v2/tasks/T-7.2/evidence/europepmc_hits.json`.

## Queries and hit counts

Europe PMC (`resultType=core`, first 100 records screened per query):

| ID | Query (abbreviated) | Total hits | Records screened |
|---|---|---|---|
| Q1 | calprotectin AND (microbiome OR microbiota OR metagenom*) AND (forecast* OR predict* OR prognos*) AND (longitudinal OR time series OR serial) AND (IBDMDB OR HMP2 OR Integrative Human Microbiome) | 43 | 43 |
| Q2 | (IBDMDB OR HMP2 OR Inflammatory Bowel Disease Multi-omics Database) AND calprotectin AND (predict* OR forecast*) | 29 | 29 |
| Q3 | (microbiome OR microbiota) AND (IBD, Crohn, UC terms) AND (flare OR relapse) AND (predict* OR forecast* OR prognos*) AND (longitudinal OR prospective) | 4,064 | 100 |
| Q4 | calprotectin AND (predict* OR forecast*) AND (microbiome OR microbiota OR metagenom* OR 16S) AND IBD terms | 3,919 | 100 |
| Q5 | (IBDMDB OR HMP2 OR iHMP) AND (longitudinal OR time series OR temporal) AND microbiome AND (machine learning OR deep learning OR forecast*) | 131 | 100 |
| Q6 | (fecal OR faecal calprotectin) AND (forecast* OR time series OR next visit OR future calprotectin) AND inflammatory bowel disease | 368 | 100 |
| Q7 | conformal AND (microbiome OR calprotectin OR inflammatory bowel disease) | 706 | 100 |
| Q8 | microbiome AND calprotectin AND (mixed OR within-person OR within-participant OR intra-individual) AND (IBD OR Crohn OR colitis) | 1,534 | 100 |

Web search tool (general web index; snippets used only to find candidate papers):
- W1 "forecasting fecal calprotectin from longitudinal gut microbiome IBDMDB HMP2 machine learning"
- W2 "microbial instability precedes Crohn's disease flare Braun 2019 Am J Gastroenterol"
- W3 "predict inflammatory bowel disease flare gut microbiome longitudinal prediction model pubmed"
- W4 "Multi-omics of the gut microbial ecosystem in inflammatory bowel diseases Lloyd-Price Nature 2019 PMID"

Targeted Europe PMC lookups (by identifier or title) were then used to read candidate abstracts: PMID 30741738, 31142855, 41287773, 42707310, 39367251, 28191884; PMCID PMC7755141, PMC12491950, PMC7500522, PMC9675750; DOI 10.1016/j.csbj.2021.11.037. A search for a 2015 Finnish study mentioned in a search snippet (calprotectin predicted from bacterial taxa) found no matching record, so it is not cited.

## Screening
- 672 records screened in total (530 unique across queries). Screening was by title, plus an automated keyword filter on title and abstract (IBDMDB/HMP2/iHMP/Lloyd-Price together with predict/forecast/prognos/relapse/flare/longitudinal/temporal). Ten records passed the filter; two were HMP2 cohort descriptions (Lloyd-Price 2019; the 2014 iHMP overview), the others were methods or review papers on other topics or diseases.
- Q7 (conformal prediction with microbiome, calprotectin or IBD): 706 hits; the screened records were off-topic (radiotherapy, hydrogels and similar word matches). No conformal-prediction paper on calprotectin or the IBD microbiome was found.
- No record was found that forecasts next-visit continuous FC from longitudinal stool metagenomics on IBDMDB/HMP2, or that applies conformal intervals to such forecasts. This is a negative result of a bounded search, not proof of absence. Records beyond the first 100 in Q3, Q4, Q6, Q7 and Q8 were not screened.

## Included papers (abstract read)

| # | Reference (short) | PMID / DOI | Why included |
|---|---|---|---|
| 1 | Lloyd-Price J, et al. Nature 2019 | PMID 31142855; 10.1038/s41586-019-1237-9 | The HMP2/IBDMDB cohort: 132 subjects followed one year, up to 24 time points |
| 2 | Braun T, et al. Am J Gastroenterol 2019 | PMID 30741738; 10.14309/ajg.0000000000000136 | Quiescent CD cohort (45 cases, 217 samples); microbial dynamics and flare prediction with machine learning |
| 3 | Halfvarson J, et al. Nat Microbiol 2017 | PMID 28191884; 10.1038/nmicrobiol.2017.4 | Long-term microbiome dynamics in IBD; inflammation not directly correlated with distance to the healthy plane |
| 4 | Hansen SH, et al. Inflamm Bowel Dis 2025 (IBSEN III) | PMID 40285477; 10.1093/ibd/izaf060 | Baseline 16S microbiome and one-year prognosis; adding microbiome to FC mildly improved UC classification |
| 5 | O'Sullivan J, et al. Gut Microbes 2025 | PMID 39812341; 10.1080/19490976.2025.2450207 | Multi-omics prediction of relapse within four years; single omics could not separate relapsers |
| 6 | Borren NZ, et al. Inflamm Bowel Dis 2020 | PMID 32766830; 10.1093/ibd/izaa183 | Quiescent IBD, protein/metabolite/microbial biomarkers of relapse, with a validation cohort |
| 7 | Lee AA, et al. Inflamm Bowel Dis 2020 | PMID 31971239; 10.1093/ibd/izz335 | Temporal microbial changes, recurrent C. difficile infection and UC flare, 57 patients |
| 8 | Serrano-Gomez G, et al. Comput Struct Biotechnol J 2021 | PMID 34938418; 10.1016/j.csbj.2021.11.037 | Shotgun metagenomic relapse-related microbiome; random-forest prediction |
| 9 | Buffet-Bataillon S, et al. Sci Rep 2022 | PMID 36402792; 10.1038/s41598-022-23757-x | 259 CD patients, serial stools; microbiota profiles and symptom severity; FC level did not change across microbiota subgroups |
| 10 | Zhang T, et al. J Inflamm Res 2025 | PMID 41287773; 10.2147/jir.s558136 | 88 IBD patients, 16S, random forest for post-treatment relapse |
| 11 | Zheng J, et al. Nat Med 2024 | PMID 39367251; 10.1038/s41591-024-03280-4 | Metagenomic IBD diagnosis (5,979 samples); microbiome models compared with FC for diagnosis, not forecasting |
| 12 | Malik ZK, et al. arXiv 2016 | arXiv:1612.05794 | FC modelling with an echo state network on 804 patients; no microbiome data |

## Seen but not included
- PMID 42707310 (UC relapse prediction with clinical features, no microbiome), and 2022-2026 reviews and methods papers returned by Q1, Q2 and Q5 (multi-omics reviews, IBD diagnosis benchmarks, temporal microbiome frameworks): not about forecasting FC or flares from IBDMDB longitudinal data, or only titles were screened.

## Positioning conclusion
Prior work in this search either (a) describes HMP2 and microbiome dynamics (Lloyd-Price, Halfvarson), (b) predicts discrete relapse or disease course from microbiome features in other cohorts with various validation designs (Braun, Borren, Lee, Serrano-Gomez, O'Sullivan, Hansen, Zhang, Buffet-Bataillon), or (c) models FC without the microbiome (Malik). None found forecasts next-visit continuous FC on IBDMDB/HMP2 against an FC-persistence or autoregressive baseline with participant-grouped evaluation. The manuscript states this as "we did not find", with the limits above.
