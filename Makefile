# Detect the operating system
detected_OS := $(shell sh -c 'uname 2>/dev/null || echo Unknown')

# Set the compiler and flags based on the operating system
# Supported OS are Mac OSX ("Darwin") and Linux ("Linux")
# Override the compiler on the command line, e.g. make cxx="g++-16 -fopenmp"
ifndef cxx

# The newest g++-NN in the PATH and the given directories
newest_gxx = $(shell for d in $(subst :, ,$(PATH)) $(1); do ls $$d/g++-* 2>/dev/null; done \
	| grep -E '/g\+\+-[0-9]+$$' | awk -F- '{print $$NF, $$0}' | sort -n | tail -1 | cut -d' ' -f2-)

# macOS: Apple's g++ is clang without OpenMP, so use the newest Homebrew GCC
ifeq ($(detected_OS), Darwin)
gxx := $(call newest_gxx,/opt/homebrew/bin /usr/local/bin)
ifeq ($(gxx),)
$(error No Homebrew GCC found (Apple's g++ has no OpenMP): run "brew install gcc", or set cxx)
endif
cxx := $(gxx) -fopenmp

# Linux: the newest versioned GCC, otherwise the default g++
else ifeq ($(detected_OS), Linux)
gxx := $(call newest_gxx,)
ifeq ($(gxx),)
gxx := $(shell command -v g++ 2>/dev/null)
endif
ifeq ($(gxx),)
$(error No g++ found: install GCC, or set cxx)
endif
cxx := $(gxx) -fopenmp

else
$(error Unsupported operating system "$(detected_OS)": only Darwin (macOS) and Linux are supported, or set cxx)
endif
endif

# Optimized build; the second line reproduces -O0 runs bitwise
cflags := -Wall -ansi -pedantic -O3
# cflags := -Wall -ansi -pedantic -O3 -ffp-contract=off
#-O3 -fsanitize=address
lp_lflags := -llapack -lblas

# OpenMP runtime: Homebrew's libomp on macOS if installed, else libgomp (make libomp_dir=)
ifeq ($(detected_OS), Darwin)
libomp_dir ?= $(firstword $(wildcard /opt/homebrew/opt/libomp/lib /usr/local/opt/libomp/lib))
endif
ifneq ($(libomp_dir),)
ld_cxx := $(filter-out -fopenmp,$(cxx))
omp_lflags := -L$(libomp_dir) -lomp -Wl,-rpath,$(libomp_dir)
omp_runtime := libomp ($(libomp_dir))
else
ld_cxx := $(cxx)
omp_lflags :=
omp_runtime := libgomp
endif

# Driver libraries: the OpenMP runtime, and zlib for the output frames
lflags := $(omp_lflags) -lz

$(info Building on $(detected_OS) with: $(cxx) $(cflags); OpenMP runtime: $(omp_runtime))

# Lists of files and directories to be built
objdir = objs
objs   = $(objdir)/file.o $(objdir)/convert_cfg.o $(objdir)/object.o $(objdir)/lbrmt_2d.o $(objdir)/frame_io.o
srcdir = src
src    = $(patsubst $(objdir)/%.o,$(srcdir)/%.cc,$(objs))
exedir = build
execs  = $(exedir)/sim_fsi $(exedir)/sim_rotate $(exedir)/sim_mix

all: $(execs)

# A Makefile target to refresh the dependency file
depend:
	$(cxx) -MM $(src) | sed 's/^\(.*\):/$(objdir)\/\1:/' >Makefile.dep

# Include the file dependencies
-include Makefile.dep

# Create a library for objects
$(objdir)/libf2d.a: $(objs)
	rm -f $(objdir)/libf2d.a
	ar rs $(objdir)/libf2d.a $^

# Create directory for objects
$(shell mkdir -p $(objdir))

# Create directory for executables
$(shell mkdir -p $(exedir))

$(exedir)/sim_fsi: $(objdir)/sim_fsi.o $(objdir)/libf2d.a
	$(ld_cxx) $(cflags) -o $@ $^ $(lflags)

$(exedir)/sim_rotate: $(objdir)/sim_rotate.o $(objdir)/libf2d.a
	$(ld_cxx) $(cflags) -o $@ $^ $(lflags)

$(exedir)/sim_mix: $(objdir)/sim_mix.o $(objdir)/libf2d.a
	$(ld_cxx) $(cflags) -o $@ $^ $(lflags)

$(objdir)/%.o: $(srcdir)/%.cc
	$(cxx) $(cflags) -c -o $@ $<

# Bitwise regression check (tests/regress/regress.sh): builds the working tree and REF, a git ref
# or a directory holding src/, runs CASES and compares the final states, e.g.
# make regress REF=main THREADS="1 6 18"
REF ?= HEAD
THREADS ?= 1 6
FORCED_THREADS ?= 6
CASES ?= ldc settle settlec mix rotate crowd4
KEEP_ORDER ?=
COMPARE_OPTS ?=
RESTART ?=
regress:
	REGRESS_CXX='$(cxx)' REGRESS_CFLAGS='$(cflags)' REGRESS_LD='$(ld_cxx)' REGRESS_LDFLAGS='$(lflags)' \
	REF='$(REF)' THREADS='$(THREADS)' \
	FORCED_THREADS='$(FORCED_THREADS)' CASES='$(CASES)' REGRESS_KEEP_ORDER='$(KEEP_ORDER)' \
	COMPARE_OPTS='$(COMPARE_OPTS)' RESTART='$(RESTART)' ./tests/regress/regress.sh

# A Makefile target to remove all the built files
clean:
	rm -rf $(execs) $(objs) libf2d.a $(objdir) $(exedir)

.PHONY: clean all depend regress