#
# makefile for Perple_X 7.3.4+
#
# This makefile is used by the GitHub Actions workflows CI.yml and
# release_all.yml to compile Perple_X on Linux, macOS and Windows.
# Both workflows invoke make from the repository root as follows:
#
# Continuous integration (CI.yml):
#
#   Linux/macOS:
#     make -C src -f makefile
#   Windows:
#     make -C src -f makefile EXT=.exe
#
# CI shared libraries:
#
#   make -C src -f makefile FLINK='-shared' FFLAGS='-fPIC -O3' EXT=<ext>
#   where <ext> is .so (Linux), .dylib (macOS) or .dll (Windows).
#
# Release binaries (release_all.yml):
#
#   Linux/macOS:
#     make -C src -f makefile STATIC=1 FC=gfortran
#   Windows:
#     make -C src -f makefile EXT=.exe STATIC=1 FC=gfortran
#
# Changes to this makefile may therefore affect both automated testing
# and the generation of platform-specific release binaries. Note that
# FFLAGS and FLINK are overridden by the CI shared-library builds.
# 
##################### COMPILER VARIABLES ####################################  
#                   
#                  FC = the name of the local fortran 77 compatible compiler
FC = gfortran
COMP77 ?= $(FC)
LINK77 ?= $(FC)
STATIC ?= 0

# Default executable extension
EXT ?=
ifeq ($(OS),Windows_NT)
  EXT := .exe
endif

FFLAGS = -O3

LDFLAGS_RUNTIME_PRE  :=
LDFLAGS_RUNTIME_POST :=

ifeq ($(STATIC),1)

  UNAME_S := $(shell uname -s 2>/dev/null)

  # ---------------- Windows (MSYS2/MinGW/Cygwin) ----------------
  ifneq (,$(filter MINGW% MSYS% CYGWIN%,$(UNAME_S)))
  # Make the whole link prefer static libs (this is the key difference on Windows)
    LDFLAGS_RUNTIME_PRE  += -static -static-libgfortran -static-libgcc -Wl,--as-needed

  # IMPORTANT: do NOT end in -Bdynamic, or gfortran�s appended libs become DLL deps
    LDFLAGS_RUNTIME_POST += -Wl,-Bstatic -lquadmath -lwinpthread
  # (optional belt+suspenders) LDFLAGS_RUNTIME_POST += -Wl,-Bstatic

  endif

  # ---------------- Linux (Ubuntu runner) ----------------
  ifeq ($(UNAME_S),Linux)
    # Take full control so no shared libgfortran/libquadmath/libgcc_s appear in ldd.
    # (Your CI allows libc/libm/ld-linux.)
    LDFLAGS_RUNTIME_PRE  += -nodefaultlibs

    # Optional; harmless on Linux, and can prevent �sticky� injected libs:
    LDFLAGS_RUNTIME_PRE  += -Wl,--as-needed

    # Absolute paths to the static archives we want
    LIBGFORTRAN_A := $(shell $(FC) -print-file-name=libgfortran.a)
    LIBQUADMATH_A := $(shell $(FC) -print-file-name=libquadmath.a)
    LIBGCC_A      := $(shell $(FC) -print-file-name=libgcc.a)
    LIBGCC_EH_A   := $(shell $(FC) -print-file-name=libgcc_eh.a)

    # Group to handle circular refs cleanly
    LDFLAGS_RUNTIME_POST += -Wl,--start-group \
                              $(LIBGFORTRAN_A) \
                              $(LIBQUADMATH_A) \
                              $(LIBGCC_A) \
                              $(LIBGCC_EH_A) \
                            -Wl,--end-group

    # System libs (dynamic) � allowed by your CI check
    LDFLAGS_RUNTIME_POST += -lm -lc
  endif

  # ---------------- macOS (Darwin) ----------------
  # Do NOT add Linux ld flags like --as-needed or --start-group here.
  # Also note: fully static libgfortran/libgcc is generally not supported on macOS.
  ifeq ($(UNAME_S),Darwin)
    # Keep empty on purpose.
  endif
endif


FLINK_PRE  += $(LDFLAGS_RUNTIME_PRE)
FLINK_POST += $(LDFLAGS_RUNTIME_POST)

MYOBJ = actcor build fluids ctransf frendly meemum convex pstable pspts psvdraw pssect pt2curv vertex werami mc_fit
all: $(MYOBJ)

LIBRARY = pscom.o pslib.o rlib.o tlib.o flib.o olib.o resub.o minime_blas.o blas2lib.o 

LIBRARY_PS = cont_lib.o pscom.o pslib.o flib.o tlib.o

clean: 
	rm -f *.o $(MYOBJ)
	test -f /tmp/testclean && sh /tmp/testclean

# Add other dependencies as necessary for further tests
tests: vertex pssect mc_fit
	$(MAKE) tests-basic
	$(MAKE) tests-mcfit
	$(MAKE) tests-harder

tests-basic: vertex pssect
	@for d in ../tests/basic/* ; do \
	   echo Test $$d ; \
	   (cd $$d ; . run) \
	done

tests-mcfit: mc_fit
	@for d in ../tests/mcfit/* ; do \
	   echo Test $$d ; \
	   (cd $$d ; . run) \
	done

tests-harder: vertex pssect
	@for d in ../tests/harder/* ; do \
	   echo Test $$d ; \
	   (cd $$d ; . run) \
	done

###################### TARGETS FOR 734+ PROGRAMS ######################### 
#
#
mc_fit: mc_fit.o mlib.o $(LIBRARY)
	$(COMP77) $(FFLAGS) $(FLINK_PRE) $@.o mlib.o $(LIBRARY) -o $@$(EXT) $(FLINK_POST)

unsplt: unsplt.o $(LIBRARY)
	$(COMP77) $(FFLAGS) $(FLINK_PRE) $@.o $(LIBRARY) -o $@$(EXT) $(FLINK_POST)

convex: convex.o $(LIBRARY)
	$(COMP77) $(FFLAGS) $(FLINK_PRE) $@.o $(LIBRARY) -o $@$(EXT) $(FLINK_POST)

meemum: meemum.o $(LIBRARY)
	$(COMP77) $(FFLAGS) $(FLINK_PRE) $@.o $(LIBRARY) -o $@$(EXT) $(FLINK_POST)

vertex: vertex.o $(LIBRARY)
	$(COMP77) $(FFLAGS) $(FLINK_PRE) $@.o $(LIBRARY) -o $@$(EXT) $(FLINK_POST)

werami: werami.o $(LIBRARY)
	$(COMP77) $(FFLAGS) $(FLINK_PRE) $@.o $(LIBRARY) -o $@$(EXT) $(FLINK_POST)

pssect: psect.o cont_lib.o $(LIBRARY)
	$(COMP77) $(FFLAGS) $(FLINK_PRE) psect.o cont_lib.o $(LIBRARY) -o $@$(EXT) $(FLINK_POST)

#rewrite: rewrite_2010.o $(LIBRARY)
#	$(COMP77) $(FFLAGS) $(FLINK_PRE) rewrite_2010.o $(LIBRARY) -o $@$(EXT) $(FLINK_POST)

pstable: pstable.o $(LIBRARY_PS)
	$(COMP77) $(FFLAGS) $(FLINK_PRE) $@.o $(LIBRARY_PS) -o $@$(EXT) $(FLINK_POST)

pspts: pspts.o $(LIBRARY_PS) 
	$(COMP77) $(FFLAGS) $(FLINK_PRE) $@.o $(LIBRARY_PS) -o $@$(EXT) $(FLINK_POST)

psvdraw: psvdraw.o $(LIBRARY_PS)
	$(COMP77) $(FFLAGS) $(FLINK_PRE) $@.o $(LIBRARY_PS) -o $@$(EXT) $(FLINK_POST)

pt2curv: pt2curv.o $(LIBRARY_PS)
	$(COMP77) $(FFLAGS) $(FLINK_PRE) $@.o $(LIBRARY_PS) -o $@$(EXT) $(FLINK_POST)

actcor: actcor.o $(LIBRARY)
	$(COMP77) $(FFLAGS) $(FLINK_PRE) $@.o $(LIBRARY) -o $@$(EXT) $(FLINK_POST)

build: build.o $(LIBRARY)
	$(COMP77) $(FFLAGS) $(FLINK_PRE) $@.o $(LIBRARY) -o $@$(EXT) $(FLINK_POST)

fluids: fluids.o $(LIBRARY)
	$(COMP77) $(FFLAGS) $(FLINK_PRE) $@.o $(LIBRARY) -o $@$(EXT) $(FLINK_POST)

ctransf: ctransf.o $(LIBRARY)
	$(COMP77) $(FFLAGS) $(FLINK_PRE) $@.o $(LIBRARY) -o $@$(EXT) $(FLINK_POST)

dew_2_ver: dew_2_ver.o $(LIBRARY)
	$(COMP77) $(FFLAGS) $(FLINK_PRE) $@.o $(LIBRARY) -o $@$(EXT) $(FLINK_POST)

stx_2_ver: stx_2_ver.o $(LIBRARY)
	$(COMP77) $(FFLAGS) $(FLINK_PRE) $@.o $(LIBRARY) -o $@$(EXT) $(FLINK_POST)

frendly: frendly.o $(LIBRARY)
	$(COMP77) $(FFLAGS) $(FLINK_PRE) $@.o $(LIBRARY) -o $@$(EXT) $(FLINK_POST)

#################################################################################
# Explicitly make objects to override the default compiler choice implemented
# on some machines.

actcor.o: actcor.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c actcor.f
blas2lib.o: blas2lib.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c blas2lib.f
build.o: build.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c build.f
convex.o: convex.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c convex.f
cont_lib.o: cont_lib.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c cont_lib.f
ctransf.o: ctransf.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c ctransf.f
dew_2_ver.o: dew_2_ver.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c dew_2_ver.f
flib.o: flib.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c flib.f
fluids.o: fluids.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c fluids.f
frendly.o: frendly.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c frendly.f
mc_fit.o: mc_fit.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c mc_fit.f
meemum.o: meemum.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c meemum.f
minime_blas.o: minime_blas.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c minime_blas.f
mlib.o: mlib.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c mlib.f
olib.o: olib.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c olib.f
pscom.o: pscom.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c pscom.f
psect.o: psect.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c psect.f
pslib.o: pslib.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c pslib.f
pspts.o: pspts.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c pspts.f
psvdraw.o: psvdraw.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c psvdraw.f
pstable.o: pstable.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c pstable.f
pt2curv.o: pt2curv.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c pt2curv.f
resub.o: resub.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c resub.f
#rewrite_2010.o: rewrite_2010.f perplex_parameters.h
#	$(COMP77) $(FFLAGS) -c rewrite_2010.f
rlib.o: rlib.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c rlib.f
stx_2_ver.o: stx_2_ver.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c stx_2_ver.f
tlib.o: tlib.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c tlib.f
unsplt.o: unsplt.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c unsplt.f
vertex.o: vertex.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c vertex.f
werami.o: werami.f perplex_parameters.h
	$(COMP77) $(FFLAGS) -c werami.f

.c.o:
	$(CC) $(CFLAGS) $(INCL) -c $<

.f.o:
	$(FC) $(FFLAGS) $(INCL) -c $<
