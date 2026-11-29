all	: urqmd.e

.PHONY: all clean distclean FORCE

urqmd.e: src/urqmd.e
	cp -f $< $@

src/urqmd.e: FORCE
	$(MAKE) -C src all

FORCE:

clean:
	$(MAKE) -C src clean

distclean:
	$(MAKE) -C src distclean
	rm -f urqmd.e
