all	: osc2u.e

.PHONY: all clean distclean FORCE

osc2u.e: src/osc2u.e
	cp -f $< $@

src/osc2u.e: FORCE
	$(MAKE) -C src all

FORCE:

clean:
	$(MAKE) -C src clean

distclean:
	$(MAKE) -C src distclean
	rm -f osc2u.e
