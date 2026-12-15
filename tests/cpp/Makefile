# Build and run the leaf test suite as plain C++ -- no R, no linking, and since
# odelia #44 nothing standing in for R either.
#
#   make          build and run
#   make build    build only
#   make clean
#
# Header locations are discovered from R if it is on the PATH (the normal case
# once BH and odelia are installed), and can be overridden:
#
#   make BH_INC=/opt/homebrew/include ODELIA_INC=../../../odelia/inst/include
#
# Falling back to a sibling odelia checkout means this works in the plant-family
# tree before anything is installed.

CXX      ?= c++
CXXSTD   ?= -std=c++20
OPT      ?= -O2
# -Werror=switch only: operating_point_kind_name switches over OperatingPointKind
# with no default, so a kind added without a name stops this build.
WARN     ?= -Wall -Wextra -Wno-unused-parameter -Werror=switch
# FMA contraction within one expression only, which is clang's default. gcc's
# default, `fast`, also fuses across statements after inlining, so two inlined
# copies of one expression can round differently and the suite's bit-identity
# checks (a surface value IS the solve's) fail. Not overridable, unlike OPT.
FP       = -ffp-contract=on

PHYLLOPTIM_INC   ?= ../../inst/include
BH_INC     ?= $(shell Rscript -e 'cat(system.file("include", package="BH"))' 2>/dev/null)
ODELIA_INC ?= $(shell Rscript -e 'cat(system.file("include", package="odelia"))' 2>/dev/null)

ifeq ($(strip $(BH_INC)),)
  BH_INC := /opt/homebrew/include
endif
ifeq ($(strip $(ODELIA_INC)),)
  ODELIA_INC := ../../../odelia/inst/include
endif

# Dependency include dirs, as -isystem flags.
#
# /usr/include is filtered out deliberately. Passing `-isystem /usr/include`
# moves it earlier in the system-header search order, and libstdc++'s <cmath>
# then cannot resolve its `#include_next <math.h>` -- the build dies with
#
#   /usr/include/c++/13/cmath:47:15: fatal error: math.h: No such file or directory
#
# which reads like a broken toolchain and is not. It bites on Linux, where
# apt's libboost-dev headers land in /usr/include and CI passes BH_INC=/usr/include.
# The compiler already searches /usr/include, so dropping the flag costs nothing.
# ⚠️ MUST EQUAL odelia's AND plant's Makevars, AND NOTHING WILL TELL YOU IF THEY
# DISAGREE. XAD's active tape is a __thread variable whose STORAGE CLASS is not
# part of the mangled name, so a mismatch links cleanly and is undefined
# behaviour. Two programs here record: test_transpose and the probes.
#
# src/Makevars carries the pair too. Measured, it need not: the shipped
# phylloptim.so contains no XAD tape symbol at all, because the R layer uses
# xad::fwd only and forward mode is tapeless. It is set there because the
# exemption is silent -- the first reverse-mode path added to src/ needs both,
# and nothing raises.
XADFLAGS = -DXAD_NO_THREADLOCAL -DXAD_USE_STRONG_INLINE
# The one translation unit odelia compiles the tape into. The installed package
# ships headers only, so this comes from a checkout -- and ODELIA_INC resolves to
# the INSTALLED headers whenever odelia is installed, which is the normal case
# here, so deriving this from it alone finds no Tape.cpp. Only test_transpose
# needs the tape, so the rest of the suite builds and runs and the transpose
# identity is the one target that silently stops being checked.
ODELIA_SRC ?= $(ODELIA_INC)/../../src
ifeq ($(wildcard $(ODELIA_SRC)/Tape.cpp),)
  ODELIA_SRC := ../../../odelia/src
endif
TAPE_SRC = $(ODELIA_SRC)/Tape.cpp

DEP_INC  = $(ODELIA_INC) $(BH_INC)
SYS_INC  = $(foreach d,$(filter-out /usr/include /usr/include/,$(strip $(DEP_INC))),-isystem $(d))
INCLUDES = -I$(PHYLLOPTIM_INC) $(SYS_INC)

.PHONY: all build clean golden psi-leaf-golden primitives-golden bench smoothness parallel
# The suite's own headers are prerequisites too: root_network.hpp holds the two
# ex-`Leaf`-default constants the golden file's bit-exactness depends on, so a
# stale rebuild after editing it would be a silently wrong baseline.
HEADERS = $(wildcard $(PHYLLOPTIM_INC)/phylloptim/*.hpp) $(PHYLLOPTIM_INC)/phylloptim.hpp \
          $(wildcard *.hpp)

# Extra arguments for the golden comparison. Empty means bit-exact, which is what
# you want locally and on the platform that generated the file. CI passes
# GOLDEN_ARGS=--cross-platform on platforms other than that one -- see the comment
# above main() in test_golden.cpp for why that is correct and not a loosening.
GOLDEN_ARGS ?=

# ⚠️ EVERY TEST PROGRAM MUST BE NAMED HERE. This Makefile lists its sources
# explicitly, and that is exactly how tests/validate/ rotted through two interface
# changes without anyone noticing (#64): a file no build touches compiles in
# nobody's head. A new .cpp under tests/cpp/ has to be named in eight places, in
# four languages, with nothing checking that they agree -- its own rule here,
# `build` or `bench`, `all`, `clean`, CMakeLists.txt, tests/cpp.R, .Rbuildignore
# and tests/cpp/.gitignore. Leave it out of one and it is in the same state as
# tests/validate/, with a newer date on it.
all: build
	./test_leaf
	./test_supplied_rows
	./test_transpose
	./test_golden $(GOLDEN_ARGS)
	./test_primitives $(GOLDEN_ARGS)

build: test_leaf test_supplied_rows test_transpose test_golden test_primitives

# Not built or run by `make all` -- it takes a few seconds and measures the
# machine as much as the code. Run it deliberately when a change might have
# moved the cost of a solve.
bench: bench_solve bench_gradient
	./bench_solve
	./bench_gradient

# #183's acceptance sweep alone: second differences of the solved outputs over
# psi_soil, PPFD, VPD and Tair. `make all` runs it too, inside test_leaf; this
# is the quick way to run it on a change to the solve.
smoothness: test_leaf
	./test_leaf smoothness

# The suite as concurrent processes, which is how CI runs it: build with
# `make -j`, then `make parallel JOBS=<cores>`. test_leaf runs as JOBS shards (see
# in_this_shard() in leaf_harness.hpp) beside the other four programs, and each
# log, kept in parallel-logs/, prints whole once all have finished. No shard alone
# compares the referee's floor of rows, so the floor is held to their sum here.
JOBS ?= 4
PARALLEL_RUNS = $(addprefix leaf.,$(shell i=0; while [ $$i -lt $(JOBS) ]; do echo $$i; i=$$((i+1)); done)) \
                supplied_rows transpose golden primitives
parallel: build
	@mkdir -p parallel-logs; \
	for r in $(PARALLEL_RUNS); do \
	  case $$r in \
	    leaf.*) cmd="./test_leaf --shard $${r#leaf.}/$(JOBS)" ;; \
	    golden|primitives) cmd="./test_$$r $(GOLDEN_ARGS)" ;; \
	    *) cmd="./test_$$r" ;; \
	  esac; \
	  ( echo "== $$cmd"; $$cmd; echo $$? > parallel-logs/$$r.status ) > parallel-logs/$$r.log 2>&1 & \
	done; \
	wait; status=0; \
	for r in $(PARALLEL_RUNS); do \
	  cat parallel-logs/$$r.log; \
	  [ "$$(cat parallel-logs/$$r.status)" = 0 ] || { echo "FAILED: $$r"; status=1; }; \
	done; \
	cat $(patsubst %,parallel-logs/%.log,$(filter leaf.%,$(PARALLEL_RUNS))) | awk -v n=$(JOBS) \
	  '/^referee rows compared in this shard:/ { s += $$7; f = $$9; k++ } \
	   END { printf "\nreferee rows compared over %d shards: %d, floor %d\n", k, s, f; \
	         exit !(k == n && s >= f) }' || { echo "FAILED: the referee's row floor"; status=1; }; \
	exit $$status

# One program from several sources, a part per subsystem sharing leaf_harness.hpp,
# compiled an object per source so that `make -j` builds the parts at once.
LEAF_SOURCES = test_leaf.cpp $(wildcard test_leaf_*.cpp)
LEAF_OBJECTS = $(LEAF_SOURCES:.cpp=.o)
test_leaf: $(LEAF_OBJECTS)
	$(CXX) $(LEAF_OBJECTS) -o $@

$(LEAF_OBJECTS): %.o: %.cpp $(HEADERS)
	$(CXX) $(CXXSTD) $(OPT) $(FP) $(WARN) $(INCLUDES) -c $< -o $@

# The one row this surface SUPPLIES rather than records, against a difference of
# the function it claims to describe. A difference of anything downstream is
# identically zero on that column, so this is the only place it can be caught.
test_supplied_rows: test_supplied_rows.cpp $(HEADERS)
	$(CXX) $(CXXSTD) $(OPT) $(FP) $(WARN) $(INCLUDES) $< -o $@

# The transpose identity, which needs no reference gradient: one tangent against
# one sweep. It is the only thing here that can see a wrong SUPPLIED row, and the
# only one that can referee the collar responses at the shipped spline
# resolution. The one program here that links the tape.
test_transpose: test_transpose.cpp $(HEADERS)
	$(CXX) $(CXXSTD) $(OPT) $(FP) $(WARN) $(XADFLAGS) $(INCLUDES) $< $(TAPE_SRC) -o $@

# Not in `all`: it answers a design question rather than guarding a property --
# what the boundary and its kernels cost the tape, region by region and kernel by
# kernel. It is
# how a design choice gets priced before it is made, and it is seconds where the
# century stand is minutes.
probe_tape_regions: probe_tape_regions.cpp $(HEADERS)
	$(CXX) $(CXXSTD) $(OPT) $(FP) $(WARN) $(XADFLAGS) $(INCLUDES) $< $(TAPE_SRC) -o $@

test_golden: test_golden.cpp $(HEADERS)
	$(CXX) $(CXXSTD) $(OPT) $(FP) $(WARN) $(INCLUDES) $< -o $@

test_primitives: test_primitives.cpp $(HEADERS)
	$(CXX) $(CXXSTD) $(OPT) $(FP) $(WARN) $(INCLUDES) $< -o $@

bench_solve: bench_solve.cpp $(HEADERS)
	$(CXX) $(CXXSTD) $(OPT) $(FP) $(WARN) $(INCLUDES) $< -o $@

bench_gradient: bench_gradient.cpp $(HEADERS)
	$(CXX) $(CXXSTD) $(OPT) $(FP) $(WARN) $(INCLUDES) $< -o $@

# Regenerate the golden file. Only ever run this deliberately: it overwrites the
# recorded behaviour, so a refactor that changed results would be rubber-stamped.
golden: test_golden
	./test_golden --generate

# The psi_leaf optimiser baseline, on the same terms as `golden` above: only ever
# deliberately. Separate from `golden` so the two files cannot be regenerated by
# accident together -- they have disjoint causes, and a diff in one is evidence
# about a different part of the model than a diff in the other.
psi-leaf-golden: test_golden
	./test_golden --generate-optima

# The primitive-level baseline, regenerated on the same terms: only ever
# deliberately, and only on macOS/arm64, which is the platform it is bit-exact on.
primitives-golden: test_primitives
	./test_primitives --generate

clean:
	rm -f test_leaf test_supplied_rows test_transpose test_golden test_primitives \
	      bench_solve bench_gradient probe_tape_regions $(LEAF_OBJECTS) \
	      parallel-logs/*.log parallel-logs/*.status
