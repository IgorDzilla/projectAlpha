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
