# Reproduction targets. "make verify" needs only Python 3.9 or later.
#
#   make verify              every square, table and explicit datum of the paper, exact arithmetic    seconds
#   make controls            build the C and C++ programs, run small complete searches,
#                            compare with the lists in data/                                          five minutes
#   make certificates-fast   rerun the Singular certificates that take seconds                        seconds
#   make certificates        rerun every Singular certificate, compare with the stored output         half an hour
#   make paper               rebuild paper/note.pdf (needs tectonic)

PYTHON ?= python3
CC ?= cc
CXX ?= c++
BUILD := build

.PHONY: verify programs controls certificates certificates-fast paper clean

verify:
	$(PYTHON) code/verify_all.py

programs: $(BUILD)/bound5 $(BUILD)/bound6 $(BUILD)/dlx_designs $(BUILD)/dlx_variant

$(BUILD):
	mkdir -p $@

$(BUILD)/bound5: programs/search/bound5b.c | $(BUILD)
	$(CC) -O2 -o $@ $< -lm

$(BUILD)/bound6: programs/search/boundn.c | $(BUILD)
	$(CC) -O2 -DN=6 -o $@ $< -lm

$(BUILD)/dlx_designs: programs/designs/dlx_designs.cpp | $(BUILD)
	$(CXX) -O2 -std=c++17 -o $@ $<

$(BUILD)/dlx_variant: programs/designs/dlx_variant.cpp | $(BUILD)
	$(CXX) -O2 -std=c++17 -o $@ $<

controls: programs
	$(PYTHON) code/run_controls.py $(BUILD)

certificates:
	$(PYTHON) code/rerun_certificates.py

certificates-fast:
	$(PYTHON) code/rerun_certificates.py --fast

paper:
	cd paper && tectonic -X compile note.tex
	cp paper/note.pdf docs/note.pdf

clean:
	rm -rf $(BUILD)
