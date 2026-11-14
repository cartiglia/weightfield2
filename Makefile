#########################################
#        Weightfield2 Makefile          #
#########################################
#
# Requirements: ROOT 6.x (root-config must be in the PATH), C++17 compiler.
#
# Targets:
#   make              build the 'weightfield' executable (release)
#   make MODE=debug   build with -O0 -g
#   make lib          build libWeightfield.so (used by run_wf.C)
#   make clean        remove all generated files

# Use the same compiler ROOT was built with (clang++ on macOS, g++ on Linux)
CXX        := $(shell root-config --cxx)
ROOTCFLAGS := $(shell root-config --cflags)
ROOTLIBS   := $(shell root-config --glibs)

MODE ?= release
ifeq ($(MODE),release)
    OPT := -O3 -ffast-math -fno-finite-math-only
else ifeq ($(MODE),debug)
    OPT := -O0 -g
else
    $(error Unknown MODE "$(MODE)". Use MODE=release or MODE=debug)
endif

CXXFLAGS := $(OPT) -Wall -Wextra -fPIC $(ROOTCFLAGS)
LDFLAGS  := $(ROOTLIBS)

# ROOT dictionary
DICT_HDR := Potentials.h Field.h Carriers.h WFGUI.h
LINKDEF  := LinkDef.h
DICT_SRC := Dict.cxx

SRCS   := Weightfield.cxx WFGUI.cxx Potentials.cxx Field.cxx Carriers.cxx $(DICT_SRC)
OBJS   := $(SRCS:.cxx=.o)
TARGET := weightfield
LIB    := libWeightfield.so

all: $(TARGET)

$(DICT_SRC): $(DICT_HDR) $(LINKDEF)
	rootcling -f $@ $(DICT_HDR) $(LINKDEF)

%.o: %.cxx $(DICT_HDR)
	$(CXX) $(CXXFLAGS) -c $< -o $@

$(TARGET): $(OBJS)
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

# Shared library, needed to run the GUI from the ROOT prompt: root -l run_wf.C
lib: $(LIB)
$(LIB): $(filter-out Weightfield.o,$(OBJS))
	$(CXX) -shared $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

debug:
	$(MAKE) MODE=debug

clean:
	rm -f $(TARGET) $(LIB) $(OBJS) $(DICT_SRC) Dict_rdict.pcm *~

.PHONY: all lib debug clean
