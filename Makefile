JOBS ?= 4

.PHONY: build release debug test test-debug

build: release

release debug:
	cmake -S numerical-solver -B $(dir_$@) -DCMAKE_BUILD_TYPE=$(mode_$@) -DBUILD_TESTING=ON
	cmake --build $(dir_$@) --config $(mode_$@) --parallel $(JOBS)

dir_release := build
dir_debug := build-debug
mode_release := Release
mode_debug := Debug

test: release
	cd build && ctest -C Release --output-on-failure

test-debug: debug
	cd build-debug && ctest -C Debug --output-on-failure

.PHONY: table check-table

table: release
	OMP_NUM_THREADS=1 python3 zachet_table.py all

check-table:
	python3 zachet_table.py check

.PHONY: all run plot transport

all: run
	python3 process_results.py

run: release
	python3 zachet_table.py run
	python3 hw_series.py calculate

plot:
	python3 process_results.py

transport: release
	OMP_NUM_THREADS=1 python3 zachet_table.py transport
	python3 process_results.py --transport-only
.PHONY: check-zachet check-head
check-zachet:
	python3 check_zachet.py $(if $(MEMBERS),--members $(MEMBERS))

check-head:
	python3 check_zachet.py --head $(if $(MEMBERS),--members $(MEMBERS))

.PHONY: hw-status hw-run hw-plot hw-drafts hw-reports
hw-status:
	python3 hw_series.py status

hw-run: release
	OMP_NUM_THREADS=1 python3 hw_series.py run $(if $(HW),--hw $(HW))

hw-plot:
	python3 hw_series.py collect $(if $(HW),--hw $(HW))

hw-drafts:
	mkdir -p build/hw
	@set -e; for name in eno3 weno5 semenov maccormack; do \
		xelatex -interaction=nonstopmode -halt-on-error -output-directory=build/hw hw/$$name.tex > build/hw/$$name.stdout || { tail -25 build/hw/$$name.stdout; exit 1; }; \
		echo build/hw/$$name.pdf; \
	done

hw-reports: hw-drafts
	cp build/hw/eno3.pdf build/hw/weno5.pdf build/hw/semenov.pdf build/hw/maccormack.pdf hw/

.PHONY: hw-maccormack
hw-maccormack: release
	python3 hw_maccormack.py
	mkdir -p build/hw
	xelatex -interaction=nonstopmode -halt-on-error -output-directory=build/hw hw/maccormack.tex
	cp build/hw/maccormack.pdf hw/maccormack.pdf

.PHONY: docs
docs:
	mkdir -p build/docs
	doxygen numerical-solver/Doxyfile

.PHONY: step-cost roe-demo
step-cost: release
	python3 step_cost.py

roe-demo: release
	python3 roe_demo.py
