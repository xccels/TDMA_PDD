include Makefile.inc

.PHONY: all lib example clean

lib:
	mkdir -p include/generated_by_sourceCode lib/generated_by_sourceCode
	$(MAKE) -C src all

example: lib
	$(MAKE) -C examples all

all: example

clean:
	$(MAKE) -C src clean
	$(MAKE) -C examples clean
