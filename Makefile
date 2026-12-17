#==============================================================================
# Makefile for FlatnessScan
#==============================================================================

# Compiler
CXX = clang++

# Base compiler flags
CXXFLAGS = -O2 -Wall -Wextra -Wno-cpp \
           -std=c++17 -stdlib=libc++ \
           -mmacosx-version-min=13.0 \
           -pthread -m64

# ROOT configuration
ROOTCFLAGS := $(shell root-config --cflags)
ROOTLIBS   := $(shell root-config --libs)

# Common module
COMMON_DIR = ../common
INCLUDES   = -I$(COMMON_DIR)

# Version strings from Git (tag + commits since tag + "-dirty" if there are
# uncommitted changes), for this repository and for ../common. They are
# printed in the banner/log and stored in the .root output file.
GIT_VERSION        := $(shell git describe --tags --always --dirty 2>/dev/null || echo unknown)
COMMON_GIT_VERSION := $(shell git -C $(COMMON_DIR) describe --tags --always --dirty 2>/dev/null || echo unknown)
VERSION_FLAGS = -DFLATNESSSCAN_GIT_VERSION='"$(GIT_VERSION)"' \
                -DCOMMON_GIT_VERSION='"$(COMMON_GIT_VERSION)"'

# Default module geometry file for "flatnessScan --modules": the copy in
# this source folder (absolute path, so the installed binary finds it).
MODULES_FLAGS = -DMODULES_DEFAULT_FILE='"$(CURDIR)/modules_L1.txt"'

# Sources
SRCS = flatnessScan.cpp \
       $(COMMON_DIR)/Points.cpp

# Objects
OBJS = $(SRCS:.cpp=.o)

# Target
TARGET = flatnessScan

# Where the built executable gets installed after every build, so it's
# always run from there (e.g. from a Dropbox working directory) rather
# than from this source directory.
BINDIR = $(HOME)/bin

# Default rule: build, then install into BINDIR. "all" is declared .PHONY
# below, so the install step runs on every "make" invocation, even when
# $(TARGET) itself was already up to date.
all: $(TARGET)
	@mkdir -p $(BINDIR)
	rm -f $(BINDIR)/$(TARGET)
	cp $(TARGET) $(BINDIR)/$(TARGET)
	@echo "Installed $(TARGET) -> $(BINDIR)/$(TARGET)"

# Link
$(TARGET): $(OBJS)
	$(CXX) $(OBJS) $(ROOTLIBS) -o $(TARGET)

# Compile
%.o: %.cpp
	$(CXX) $(CXXFLAGS) $(ROOTCFLAGS) $(INCLUDES) $(VERSION_FLAGS) $(MODULES_FLAGS) -c $< -o $@

# version.stamp is rewritten only when the Git version strings change, so
# flatnessScan.o is recompiled whenever the version changes (e.g. after a
# commit or tag) even if flatnessScan.cpp itself did not.
version.stamp: FORCE
	@echo '$(GIT_VERSION) $(COMMON_GIT_VERSION)' | cmp -s - $@ 2>/dev/null || \
		echo '$(GIT_VERSION) $(COMMON_GIT_VERSION)' > $@

flatnessScan.o: version.stamp

# Clean
clean:
	rm -f $(OBJS) $(TARGET) version.stamp
	find . -name "*.dSYM" -type d -exec rm -rf {} +

.PHONY: all clean FORCE
FORCE:
