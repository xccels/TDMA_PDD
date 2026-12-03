.SUFFIXES: .cuf .o
.PHONY: all clean

include ../Makefile.inc

LIBNAME = libpdd_tdma.a
LIBDIR = ../lib/generated_by_sourceCode
INCDIR = ../include/generated_by_sourceCode
OBJS = m_precision.o nvtx.o tdma_singlegpu.o global_host.o batch.o \
       global_dev.o tdma_sub.o tdma_main.o

all: $(LIBDIR)/$(LIBNAME) inc

$(LIBDIR)/$(LIBNAME): $(OBJS)
	mkdir -p $(LIBDIR)
	ar rcs $@ $(OBJS)

inc: $(LIBDIR)/$(LIBNAME)
	mkdir -p $(INCDIR)
	cp *.mod $(INCDIR)/

%.o: %.cuf
	$(FC) $(FLAGS) -c $< -o $@

nvtx.o: nvtx.cuf m_precision.o
tdma_singlegpu.o: tdma_singlegpu.cuf m_precision.o
global_host.o: global_host.cuf m_precision.o
batch.o: batch.cuf m_precision.o tdma_singlegpu.o global_host.o
global_dev.o: global_dev.cuf m_precision.o global_host.o batch.o
tdma_sub.o: tdma_sub.cuf m_precision.o global_dev.o tdma_singlegpu.o
tdma_main.o: tdma_main.cuf m_precision.o global_host.o global_dev.o batch.o tdma_sub.o

clean:
	rm -f *.o *.mod $(LIBDIR)/$(LIBNAME) $(INCDIR)/*.mod
