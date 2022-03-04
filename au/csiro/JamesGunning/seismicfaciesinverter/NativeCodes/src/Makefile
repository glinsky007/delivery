include ../../Makefile.${CSIRO_OSTYPE}

SRC =  mrf.cpp MRFOptimiser.cpp graph.cpp maxflow.cpp LBList.cpp

# g++ here...
CC = CXX

WARN   = #-W -Wall
OPT ?= -O3

ifeq (debug,$(findstring debug,$(MAKECMDGOALS)))
	OPT = -g -pg 
endif

CPPFLAGS = $(PIC) $(OPT) $(WARN) 

ifeq (64,$(findstring 64,$(CSIRO_OSTYPE)))
	CPPFLAGS += -DUSE_64_BIT_PTR_CAST
endif

# build universal libs on darwin
ifeq (Darwin,$(findstring Darwin,$(CSIRO_OSTYPE)))
	CPPFLAGS += $(CFLAGS_UNIVERSAL) 
endif

OBJ = $(SRC:.cpp=.o)


debug: all

all: libMRF_BK.a 

libMRF_BK.a: $(OBJ)
	rm -f libMRF_BK.a
	ar ruc libMRF_BK.a $(OBJ)
	$(RANLIB) libMRF_BK.a

install: all
	mkdir -p ../lib/$(CSIRO_OSTYPE)
	cp libMRF_BK.a ../lib/$(CSIRO_OSTYPE)

clean: 
	rm -f $(OBJ) core libMRF_BK.a

allclean: clean
	rm -f libMRF_BK.a ../lib/$(CSIRO_OSTYPE)/libMRF_BK.a 

depend:
	@makedepend -Y -- $(CPPFLAGS) -- $(SRC) 2>> /dev/null

# DO NOT DELETE THIS LINE -- make depend depends on it.

mrf.o: mrf.h
MRFOptimiser.o: energy.h graph.h block.h mrf.h MRFOptimiser.h LBList.h
graph.o: graph.h block.h mrf.h
maxflow.o: graph.h block.h mrf.h
LBList.o: LBList.h

