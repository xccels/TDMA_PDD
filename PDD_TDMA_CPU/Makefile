# Compiler and complilation flag are included in Makefile.inc
include Makefile.inc

lib:
	mkdir -p include/generated_by_sourceCode lib/generated_by_sourceCode
	cd src; make all

example:
	cd examples; make all

all:
	mkdir -p include/generated_by_sourceCode lib/generated_by_sourceCode
	cd src; make all
	cd examples; make all

clean:
	cd src; make clean
	cd examples; make clean
