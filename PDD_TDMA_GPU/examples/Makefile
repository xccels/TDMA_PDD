.SUFFIXES: .cuf .o
.PHONY: all clean

include ../Makefile.inc

VERSION ?= v2026_PDD
EXE = tdma_$(VERSION)
INCDIR = ../include/generated_by_sourceCode
LIBDIR = ../lib/generated_by_sourceCode
LIB = -L$(LIBDIR) -lpdd_tdma $(LIBCUDA)
INC = -I$(INCDIR) -I../include
OBJS = strings.o geometry.o initialize.o solver_main.o main.o

all: $(EXE)

$(EXE): $(OBJS)
	$(FC) $(FLAGS) -o $@ $(OBJS) $(INC) $(LIB)
	mv $@ ../run/

%.o: %.cuf
	$(FC) $(FLAGS) -c $< -o $@ $(INC)

strings.o: strings.cuf
	$(FC) $(FLAGS) -Mbackslash -c $< -o $@ $(INC)
geometry.o: geometry.cuf $(INCDIR)/global_host.mod $(INCDIR)/global_dev.mod
initialize.o: initialize.cuf strings.o $(INCDIR)/global_host.mod $(INCDIR)/global_dev.mod
solver_main.o: solver_main.cuf $(INCDIR)/global_host.mod $(INCDIR)/global_dev.mod $(INCDIR)/tdma_main.mod
main.o: main.cuf geometry.o initialize.o solver_main.o

$(INCDIR)/global_host.mod $(INCDIR)/global_dev.mod $(INCDIR)/tdma_main.mod:
	$(MAKE) -C ../src all

clean:
	rm -f *.o *.mod $(EXE) ../run/$(EXE)
