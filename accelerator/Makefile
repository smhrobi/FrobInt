CXX ?= g++
CXXFLAGS ?= -O3 -std=c++20 -Wall -Wextra
ifneq ($(FLINT_PREFIX),)
CPPFLAGS += -I$(FLINT_PREFIX)/include
LDFLAGS += -L$(FLINT_PREFIX)/lib -Wl,-rpath,$(FLINT_PREFIX)/lib
endif
LDLIBS += -lflint -lmpfr -lgmp
frob-line: line.cpp
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $< $(LDFLAGS) $(LDLIBS) -o $@
