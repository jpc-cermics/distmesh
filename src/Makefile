#/* -*- Mode: Makefile -*- */
SHELL = /bin/sh
SILENT=$(findstring -s,$(MFLAGS))

TOP=..

include $(TOP)/Path.incl 
include $(TOP)/$(SCIDIR)/Makefile.incl

NSP=$(TOP)/$(SCIDIR)/bin/nsp

# we first run the builder which generates Makelib and loader.sce
# (and compiles when nsp can run make, as on linux). Then we run
# Makelib: when cross compiling, nsp runs under wine and cannot run
# make, thus the library is only built at this step.

all::
	@if test "x$(SILENT)" != "x-s"; then echo "running builder"; fi && \
		$(NSP) -nw -e "exec('builder.sce');quit" -errcatch > /dev/null ;
	@if test -f Makelib; then \
		$(MAKE) -s -f Makelib $(MFLAGS); \
	fi

tests	:: all

clean	::
	@if test -f Makelib; then make -s -f Makelib clean;fi

distclean::
	@if test -f Makelib; then make -s -f Makelib distclean;fi
	@$(RM) -f Makelib




