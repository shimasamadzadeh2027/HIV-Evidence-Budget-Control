# Data provenance and local acquisition

## Included: Luo et al. (AutoVac), fitted parameter summaries

Luo R, Piovoso MJ, Martinez-Picado J, Zurakowski R (2012). HIV Model Parameter Estimates from Interruption Trial Data including Drug Efficacy and Reservoir Dynamics. PLoS ONE 7(7): e40198. https://doi.org/10.1371/journal.pone.0040198 (Table 2).

Copyright 2012 Luo et al. The publisher's article identifies its license as Creative Commons Attribution, permitting redistribution with credit: https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0040198 . The original license and attribution remain applicable; the CSV is a transcription/adaptation of the table, not a new claim of ownership over the source values. The published article notice does not specify a version number in its displayed text. The direct table identifier is https://doi.org/10.1371/journal.pone.0040198.t002. See `../THIRD_PARTY_NOTICES.md` and `../RIGHTS.md` for the file-specific licensing scope. General PLOS reuse guidance: https://journals.plos.org/plosone/s/licenses-and-copyright .

`luo_table2.csv` is the V8 CSV of reported base-10 log means and SDs for patients 1–8, 10 and 11. Column prefixes `log_` and `sd_` denote the mean and SD on the base-10 log scale. `s,d,beta,delta,p,eta,r` correspond to source rate parameters and efficacy/reservoir terms. The model exponentiates the means and sets clearance to 18.8/day. SDs are archived but not sampled by the V8 model; full joint MCMC draws and original AutoVac measurements are not included. `reference_results` contains simulations derived from those published fits, with the original numerical values retained. The source authors are not implied to endorse this research.

## Omitted: Stafford et al. fitted parameters

Stafford MA, Corey L, Cao Y, Daar ES, Ho DD, Perelson AS (2000). Modeling plasma virus concentration during primary HIV infection. Journal of Theoretical Biology 203(3):285–301. https://doi.org/10.1006/jtbi.2000.1076 , Table 2.

The publisher page does not establish an explicit open redistribution license for the table. The numeric table and all corresponding per-fit vectors/results are therefore omitted as a precaution, without claiming that the underlying numerical facts are necessarily copyrightable. Access the article through its DOI or a library. If authorized to use it, enter the ten rows of Table 2 in a local copy of `stafford_table2.template.csv`, with columns `patient,d,beta_times_1000,delta,production,J`. Use the printed numerical values: `d` is the target-cell death rate, `beta_times_1000` is the printed infection-rate column (the table's k in units of 10^-3), `delta` is infected-cell death rate, `production` is the table's pi, and `J` is the final column (unused in the simulation). Do not apply unit conversions manually. Then run:

```bash
python code/prepare_inputs.py --stafford /path/to/your_local_stafford.csv
```

The original driver uses T0=10 cells/uL and c=3/day, sets s=10d, multiplies the printed infection-rate values by 0.001/2000, and multiplies production by 2000 to approximate RNA copies/mL. Verify every transcribed cell against the source. These fits are from primary untreated infection; they are not validation of ART response.

## Omitted: ACTG 315 longitudinal clinical data

Official source: Hulin Wu, UTHealth Houston School of Public Health, ACTG 315 Longitudinal Data: Viral Load and CD4+ T Cell Counts for Time-Varying Coefficient Models.

- Source page: https://sph.uth.edu/dept/bads/faculty-home/hulinwu/datasets/actg315longitudinaldataviralload
- Original data file: https://sph.uth.edu/dept/bads/faculty-home/hulinwu/datasets/data/ACTG315LongitudinalDataViralLoadData.txt

The page requests appropriate citation but does not state explicit redistribution terms. Retrieve the file locally through the official source only if permitted under its terms and relevant ethical requirements. Do not send it to the repository. The public package intentionally omits the original/transcribed participant records, participant-level derived outputs, clinical figure and all ACTG-related result files. Save the original text privately and run:

```bash
python code/prepare_inputs.py --actg /path/to/ACTG315LongitudinalDataViralLoadData.txt
make clinical
```

The parser expects `Obs.No Patid Day log10(RNA) CD4`, checks for 361 measurements from 46 coded participants, preserves source row order, ignores CD4, and writes the local transcription consumed by the unchanged V8 clinical script. Values of 1.6990 indicate the source's imputed nondetects (50 copies/mL); the replay uses the 100-copy/mL assay limit. Clinical record replay is not a causal evaluation of a hypothetical treatment.

Required source citations include Lederman MM et al. (1998), Journal of Infectious Diseases 178:70–79, https://doi.org/10.1086/515591 ; Connick E et al. (2000), Journal of Infectious Diseases 181:358–363, https://doi.org/10.1086/315171 ; and the UTHealth dataset page above. Review the provider's citation instructions and confirm applicable rights before using or sharing clinical records.

## Synthetic models

The 100 basic, 100 macrophage and 100 resistance models are computational stress tests generated by `code/run.py` using random seed 2026. They are not patient records. Their exported vectors and simulation results are included. The AutoVac ideal and capped scenarios use the same ten fitted sets and are not independent patients.
