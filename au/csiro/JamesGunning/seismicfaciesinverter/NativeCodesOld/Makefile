include ../Makefile.${CSIRO_OSTYPE}

SRC =  mrf.cpp MRFOptimiser.cpp graph.cpp maxflow.cpp LinkedBlockList.cpp example3D.cpp

CC = g++

#ifeq (cygwin-32,$(findstring cygwin-32,$(CSIRO_OSTYPE)))
#   CXX = i686-pc-mingw32-g++  
#endif

WARN   = #-W -Wall
OPT ?= -O3

ifeq (debug,$(findstring debug,$(MAKECMDGOALS)))
	OPT = -g -pg 
endif

CPPFLAGS = -fPIC $(OPT) $(WARN) #-m32

ifeq (x86_64,$(findstring x86_64,$(CSIRO_OSTYPE)))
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
	mkdir -p $(CSIRO_OSTYPE)
	cp libMRF_BK.a $(CSIRO_OSTYPE)

# test binary
example3D: install $(OBJ)
	$(CC) example3D.o -L$(CSIRO_OSTYPE) -lMRF_BK -o $(CSIRO_OSTYPE)/example3D

clean: 
	rm -f $(OBJ) core libMRF_BK.a

allclean: clean
	rm -f libMRF_BK.a $(CSIRO_OSTYPE)/libMRF_BK.a 

depend:
	@makedepend -Y -- $(CPPFLAGS) -- $(SRC) 2>> /dev/null

# DO NOT DELETE THIS LINE -- make depend depends on it.

mrf.o: mrf.h
MRFOptimiser.o: energy.h graph.h block.h mrf.h MRFOptimiser.h LinkedBlockList.h
graph.o: graph.h block.h mrf.h
maxflow.o: graph.h block.h mrf.h
LinkedBlockList.o: LinkedBlockList.h

