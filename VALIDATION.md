# Public package assembly checks

- All nine original V8 Python scripts and `requirements.txt` are byte-for-byte copies of the original manuscript archive. No scientific algorithms or equations were altered.
- 11 public reference CSVs retain only the allowed cohort rows (AutoVac capped, AutoVac ideal, Synthetic basic, Macrophage, Resistance). All ACTG clinical files and Stafford rows are absent.
- `make smoke` passed: 1,005 policy sequences and 10 freshly rerun public simulation cases; all 18 numerical metrics agreed with V8 within the documented tolerances (relative 1e-8, absolute 1e-7).
- The new local input converter was checked using a temporary fixture constructed from the existing private V8 data (not an independent retrieval of the source). It reproduced the V8 ACTG transcription and Stafford numerical values; the original clinical replay then reproduced the V8 summary CSV byte for byte. All temporary restricted inputs and generated outputs were removed before archiving.
- The full 4,720-run public suite and complete 5,580-run V8 suite were not repeated during this packaging operation. The reference files contain original V8 results, not newly generated full results.
- Tests ran with Python and the installed dependency versions listed in requirements.txt; a clean virtual environment installation was not repeated here.

## Final pre-deposit re-audit (2026-12-28)

- Extracted the previous public ZIP into a separate directory and verified its SHA-256 manifest. Independently compared every original Python script and the Luo source CSV to the V8 manuscript ZIP; all matched byte for byte.
- Compared every row of all 11 reference CSVs to the corresponding V8 CSV filtered by the five explicitly allowed cohort names; all rows and cells matched exactly. No Stafford or ACTG participant rows, raw measurements, manuscript PDFs, historical MATLAB files or internal review files were found in the release.
- Re-ran `make smoke` in the extracted directory using the documented dependency versions: 1,005 policy sequences passed; 10 independent reruns matched all 18 V8 metrics.
- Added file-specific licensing and third-party attribution; no scientific algorithms, data values or stored results were changed.
- No independent legal determination of ownership or institutional rights is made. The Luo table's source license was verified on the publisher website; its displayed notice does not give a version. The original published table transcription was not independently re-keyed during this audit.
