.SUFFIXES: .cuf .o
.PHONY: all clean

include ../Makefile.inc

LIBNAME = libpipelined_tdma.a

OBJS = m_precision.o nvtx.o cusparse_gtsv2.o tdma_singlegpu.o \
       global_host.o batch.o global_dev.o \
       tdma_sub.o tdma_main.o 


#####################################################
all: $(LIBNAME) inc

# MAIN
$(LIBNAME): $(OBJS)
	ar rcs $@ $(OBJS)
	mv $@ ../lib/generated_by_sourceCode
inc: $(LIBNAME)
	cp *.mod ../include/generated_by_sourceCode

# COMPILE
%.o: %.cuf
	$(FC) $(FLAGS) -c $< -o $@

# CLEAN
clean:
	rm -rf ../lib/generated_by_sourceCode/$(LIBNAME) 
	rm -rf ../include/generated_by_sourceCode/*.mod
	rm -rf *.o *.mod
