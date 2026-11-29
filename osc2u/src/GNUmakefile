# ===========================================================================
#  Makefile osc2u                                    Chun Shen Mar. 19, 2013
# ===========================================================================
##
##  Build variables
##    FC      Fortran compiler [gfortran]
##    FFLAGS  Fortran compiler flags [-O3 -Wall]
##    MAIN    executable name [osc2u.e]
##
##  Usage : 	(g)make	[all]		compile the whole project		
##			install		make all and copy binary to $INSTPATH
##			clean		remove object files
##			distclean	remove all objectsfiles and binaries
##  


# ----------------------------------------- 


.DEFAULT_GOAL := all

ifeq ($(origin FC), default)
FC = gfortran
endif
FC ?= gfortran
FFLAGS ?= -O3 -Wall

# --------------- Files involved ------------------

ifeq "$(MAIN)" ""
MAIN		=	osc2u.e
endif

SRC		=	osc2u.f pdg2ityp.f vni_procev.f blockres.f dectim.f \
			gnuranf.f


# -------------------------------------------------

OBJDIR		=	obj
OBJECTS		=	$(addprefix $(OBJDIR)/, $(addsuffix .o, \
			$(basename $(SRC))))
TARGET		=	$(MAIN)
INSTPATH	=	../

# --------------- Pattern rules -------------------

$(OBJDIR)/%.o: %.f GNUmakefile | $(OBJDIR)
	$(FC) $(FFLAGS) -c $< -o $@

# -------------------------------------------------

.PHONY:		all help mkobjdir clean distclean install

all:		$(TARGET)

help:
		@grep '^##' GNUmakefile

mkobjdir:	$(OBJDIR)

$(OBJDIR):
	mkdir -p $@

$(TARGET):	$(OBJECTS)
	$(FC) $(FFLAGS) $(LDFLAGS) -o $@ $(OBJECTS)

clean:
	$(RM) $(OBJECTS)

distclean:
	$(RM) $(TARGET)
	$(RM) -r $(OBJDIR)

install:	$(TARGET)
		cp $(TARGET) $(INSTPATH)

# --------------- Dependencies -------------------

$(OBJDIR)/osc2u.o:      ucoms.f comres.f
$(OBJDIR)/vni_procev.o: ucoms.f comres.f
$(OBJDIR)/blockres.o:   comres.f
$(OBJDIR)/dectim.o:     ucoms.f
