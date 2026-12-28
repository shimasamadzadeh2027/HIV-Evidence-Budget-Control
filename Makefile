.PHONY: all full public smoke test clinical check-inputs dirs
all: full
public: dirs test
	python code/public_check.py --all
smoke: dirs test
	python code/public_check.py
test:
	python code/test_policy.py
dirs:
	mkdir -p results figures
check-inputs:
	@test -f data/stafford_table2.csv || (echo 'Missing local Stafford input. See data/README.md.'; exit 1)
	@test -f data/actg315_transcription.txt || (echo 'Missing local ACTG 315 input. See data/README.md.'; exit 1)
full: dirs check-inputs test
	python code/run.py
	python code/report.py
	python code/audit.py
	python code/feasibility.py
	python code/ablation.py
	python code/independent_check.py
	python code/clinical_replay.py
clinical: dirs
	@test -f data/actg315_transcription.txt || (echo 'Missing local ACTG 315 input. See data/README.md.'; exit 1)
	python code/clinical_replay.py
