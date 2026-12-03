.SUFFIXES: .cuf .o
.PHONY: all clean

include ../Makefile.inc

#VERSION  = v0201_Dgtsv2 # cusparseDgtsv2 baseline
#VERSION = v0201_pLU # cusparseDgtsvInterleavedBatchAlgo1 baseline
VERSION = v0201_pThomasManual # parallelThomasManual baseline

EXE		= tdma_${VERSION}
BIN = flatcuda

LIB   	      = $(LIBCUDA)\
					  -L ../lib/generated_by_sourceCode -lpipelined_tdma
INC	   		= -I ../include/generated_by_sourceCode \
	   			  -I ../include

OBJS = strings.o ran_gen.o geometry.o \
       initialize.o solver_main.o main.o

#######################################################
all: $(EXE)

# MAIN
$(EXE): $(OBJS)
	$(FC) $(FLAGS) -o $@ $(OBJS) $(INC) $(LIB)
	mv ${EXE} ../run

# COMPILE
%.o: %.cuf
	${FC} ${FLAGS} -c $< -o $@ $(INC)
strings.o: strings.cuf
	$(FC) $(FLAGS) -Mbackslash -c $< -o $@ $(INC)

# CLEAN
clean:
	rm -f *.o *.mod $(BIN)
